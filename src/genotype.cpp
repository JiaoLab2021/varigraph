// g++ -c src/genotype.cpp -std=c++17 -O3 -march=native

#include "../include/genotype.hpp"
#include "../include/construct_index.hpp"
#include "../include/logger.hpp"
#include "../include/progress_tracker.hpp"

#include <cfloat>
#include <stdexcept>
#include "../include/bgzf_file.hpp"

using namespace std;

// global variable

std::mutex genotypeLogMutex;


// ------ CPU-independent long double math ------
// On x86 glibc computes expl, logl, log10l and powl with x87 instructions whose last bits differ between Intel and AMD CPUs.
// For the x87 80-bit format the functions below use only +, -, *, / and exact scaling instead; other long double formats keep libm, which is software there.

#if LDBL_MANT_DIG == 64
static const long double LN2_HI = 0x1.62e42fefa39ep-1L;  // ln(2) to 48 bits: k * LN2_HI is exact for |k| < 2^16
static const long double LN2_LO = 1.688525005076197806790396e-15L;  // ln(2) - LN2_HI

// exp(x) within about one ulp: x = k * ln(2) + r with |r| <= ln(2) / 2, then Taylor series of exp(r).
static long double exp_ld(long double x) {
    static const long double c[] = {  // 1 / i!
        1.0L, 1.0L, 5.0e-1L, 1.666666666666666666666666667e-1L, 4.166666666666666666666666667e-2L,
        8.333333333333333333333333333e-3L, 1.388888888888888888888888889e-3L, 1.984126984126984126984126984e-4L,
        2.480158730158730158730158730e-5L, 2.755731922398589065255731922e-6L, 2.755731922398589065255731922e-7L,
        2.505210838544171877505210839e-8L, 2.087675698786809897921009032e-9L, 1.605904383682161459939237717e-10L,
        1.147074559772972471385169798e-11L, 7.647163731819816475901131986e-13L};
    if (std::isnan(x)) return x;
    if (x < -11400.0L) return 0.0L;
    if (x > 11357.0L) return HUGE_VALL;
    const long double shift = 0x1.8p63L;  // adding and subtracting it rounds to the nearest integer
    const long double k = (x * 1.442695040888963407359924681L + shift) - shift;
    const long double r = (x - k * LN2_HI) - k * LN2_LO;
    long double p = c[15];
    for (int i = 14; i >= 0; --i) p = p * r + c[i];
    return std::scalbn(p, static_cast<int>(k));
}

// log(x) within about one ulp: x = 2^e * (1 + f) with sqrt(1/2) <= 1 + f < sqrt(2), then the atanh series (as in fdlibm).
static long double log_ld(long double x) {
    static const long double c[] = {  // 2 / (2i + 1), i = 1..13
        6.666666666666666666666666667e-1L, 4.0e-1L, 2.857142857142857142857142857e-1L,
        2.222222222222222222222222222e-1L, 1.818181818181818181818181818e-1L, 1.538461538461538461538461538e-1L,
        1.333333333333333333333333333e-1L, 1.176470588235294117647058824e-1L, 1.052631578947368421052631579e-1L,
        9.523809523809523809523809524e-2L, 8.695652173913043478260869565e-2L, 8.0e-2L, 7.407407407407407407407407407e-2L};
    if (std::isnan(x)) return x;
    if (x < 0.0L) return NAN;
    if (x == 0.0L) return -HUGE_VALL;
    if (std::isinf(x)) return x;
    int e;
    long double m = std::frexp(x, &e);  // m in [0.5, 1)
    if (m < 0.7071067811865475244008443621L) {
        m *= 2.0L;
        --e;
    }
    const long double f = m - 1.0L, s = f / (2.0L + f), z = s * s, hfsq = 0.5L * f * f;
    long double R = c[12];
    for (int i = 11; i >= 0; --i) R = R * z + c[i];
    R *= z;
    return e * LN2_HI - ((hfsq - (s * (hfsq + R) + e * LN2_LO)) - f);
}

// Rounding error of the product p = a * b (Dekker; the 64-bit significand splits into two 32-bit halves).
static long double mul_err(long double a, long double b, long double p) {
    const long double split = 4294967297.0L;  // 2^32 + 1
    const long double ta = split * a, ah = ta - (ta - a), al = a - ah;
    const long double tb = split * b, bh = tb - (tb - b), bl = b - bh;
    return ((ah * bh - p) + ah * bl + al * bh) + al * bl;
}

// x^n for finite x and moderate n (here 0 <= x < 2, |n| <= 255): glibc powl's multiplications for |n| <= 3, error-compensated powering above.
static long double powi_ld(long double x, int n) {
    if (n > -4 && n < 4) {
        if (n < 0) {
            x = 1.0L / x;
            n = -n;
        }
        long double r = 1.0L;
        for (; n; n >>= 1, x *= x) {
            if (n & 1) r *= x;
        }
        return r;
    }
    const bool invert = n < 0;
    unsigned int m = invert ? 0u - static_cast<unsigned int>(n) : static_cast<unsigned int>(n);
    long double rh = 1.0L, rl = 0.0L, xh = x, xl = 0.0L;
    for (;;) {
        if (m & 1) {
            const long double p = rh * xh, e = mul_err(rh, xh, p) + (rh * xl + rl * xh);
            rh = p + e;
            rl = e - (rh - p);
        }
        if ((m >>= 1) == 0) break;
        const long double p = xh * xh, e = mul_err(xh, xh, p) + 2.0L * xh * xl;
        xh = p + e;
        xl = e - (xh - p);
    }
    if (!invert) return rh + rl;
    const long double q = 1.0L / rh, t = q * rh;  // 1 / (rh + rl) = q + q * (1 - q * (rh + rl)); 1 - t is exact
    return q + q * (((1.0L - t) - mul_err(q, rh, t)) - q * rl);
}

static long double log10_ld(long double x) { return log_ld(x) * 0.4342944819032518276511289189L; }  // log(x) / ln(10)
#else
static long double exp_ld(long double x) { return std::exp(x); }
static long double log_ld(long double x) { return std::log(x); }
static long double log10_ld(long double x) { return std::log10(x); }
static long double powi_ld(long double x, int n) { return std::pow(x, n); }
#endif


/**
 * @author zezhen du
 * @date 2023/12/04
 * @version v1.0.1
 * @brief genotype
 *
 * @param mFastaLenMap           chromosome length
 * @param GraphMap               output of construct_index: map<string, map<uint32_t, nodeSrt>>
 * @param hapMap                 Contains all haplotypes
 * @param vcfHead                the VCF file comment lines
 * @param vcfInfoMap             VCF information
 * @param hapIdxQRmap            map<hapIdx, tuple<quotient, remainder> >
 * @param sampleType             specify the genotype of the reference genome (hom/het)
 * @param samplePloidy           sample ploidy
 * @param hapKmerCoverage        haplotype k-mer coverage
 * @param sampleName             sample name
 * @param kmerLen
 * @param haploidNum             the haploid number for genotyping
 * @param chrLenThread           Chromosome granularity
 * @param transitionProType      transition probability type
 * @param svGenotypeBool         structural variation genotyping only
 * @param threads
 * @param debug
 * @param minSupportingGQ        minimum site quality (GQ) value for genotype
 *
 * @return 0
**/
int GENOTYPE::genotype(
    const unordered_map<string, uint32_t> & mFastaLenMap,
    map<string, map<uint32_t, nodeSrt> > & GraphMap,
    const map<uint16_t, string> & hapMap,
    const string& vcfHead,
    map<string, map<uint32_t, vector<string> > > & vcfInfoMap,
    const unordered_map<uint16_t, tuple<uint16_t, uint16_t> >& hapIdxQRmap,
    const string& sampleType,
    const uint32_t& samplePloidy,
    const float& hapKmerCoverage,
    const string& sampleName,
    const uint32_t kmerLen,
    uint32_t haploidNum,
    uint32_t chrLenThread,
    const string& transitionProType,
    const bool& svGenotypeBool,
    uint32_t threads,
    const bool & debug,
    const float & minSupportingGQ
) {
    stage_stream() << "Genotyping ...\n";  // print log

    // debug
    if (debug) threads = 1;

    struct Window {
        map<string, map<uint32_t, nodeSrt>>::iterator chromosome;
        map<uint32_t, nodeSrt>::iterator begin;
        map<uint32_t, nodeSrt>::iterator end;
    };
    vector<Window> windows;

    log_stream() << "  - Applying forward and backward algorithm ...\n";

    haploidNum = min(haploidNum, static_cast<uint32_t>(hapMap.size()));  // We need more haplotypes for genotyping than are present in the VCF file, so we will use the number of haplotypes from the VCF file instead.

    for (auto iter1 = GraphMap.begin(); iter1 != GraphMap.end(); iter1++) {  // map<string, map<uint32_t, nodeSrt> >: map<chr, map<nodeStart, nodeSrt> >
        // chromosome length
        string chromosome = iter1->first;
        uint32_t chrLen;

       auto findIter = mFastaLenMap.find(chromosome);  // chromosome length

        // Check if the chromosome is present in the reference genome
        if (findIter == mFastaLenMap.end()) {  // if not
            error_stream() << "'" << chromosome << "' does not exist in the reference genome." << endl;
            exit(1);
        } else {  // yes
            chrLen = findIter->second;  // chromosome length
        }

        uint32_t chrLenThreadTmp = min(chrLenThread, chrLen);  // Prevent chromosome granularity from being larger than chromosome length

        uint32_t stepsNumber = ceil(double(chrLen)/chrLenThreadTmp);  // Step count

        // Consecutive half-open ranges own disjoint nodes and retain the original Mb boundaries.
        auto windowBegin = iter1->second.begin();
        for (uint32_t i = 0; i < stepsNumber; i++) {
            const uint64_t stepEnd = (static_cast<uint64_t>(i) + 1) * chrLenThreadTmp;
            if (windowBegin == iter1->second.end()) break;
            auto windowEnd = windowBegin;
            while (windowEnd != iter1->second.end() && windowEnd->first <= stepEnd) ++windowEnd;

            windows.push_back({iter1, windowBegin, windowEnd});
            windowBegin = windowEnd;
        }
    }

    // Workers take the next window as soon as they finish; no FIFO result wait is needed.
    {
        ProgressTracker progress(windows.size());
        ThreadPool pool(threads);
        pool.parallel_for(windows.size(), [&](size_t index) {
            const auto& window = windows[index];
            for_bac_post_run(window.chromosome, hapMap, sampleType, samplePloidy,
                            hapKmerCoverage, hapIdxQRmap, window.begin, window.end,
                            kmerLen, haploidNum, transitionProType, svGenotypeBool, vcfInfoMap);
            progress.hit();
        });
    }

    malloc_trim(0);

    // save
    string outputFileName = sampleName + ".varigraph.vcf.gz";
    GENOTYPE::save(GraphMap, vcfHead, vcfInfoMap, sampleName, outputFileName, minSupportingGQ, threads);

    return 0;
}

/**
 * @author zezhen du
 * @date 2023/12/04
 * @version v1.0.1
 * @brief forward/backward run
 *
 * @param startNodeIter        node iterator
 * @param hapMap               haplotype information
 * @param sampleType           specify the genotype of the sample genome (hom/het)
 * @param samplePloidy         sample ploidy
 * @param hapKmerCoverage      haplotype k-mer coverage
 * @param hapIdxQRmap          map<hapIdx, tuple<quotient, remainder> >
 * @param newStartNodeIterL    first node of this window
 * @param newStartNodeIterR    one past the last node of this window
 * @param kmerLen
 * @param haploidNum           the haploid number for genotyping
 * @param transitionProType    transition probability type
 * @param svGenotypeBool       structural variation genotyping only
 * @param vcfInfoMap           VCF information, map<chromosome, map<start, vector> >
 *
 * @return 0
**/
int GENOTYPE::for_bac_post_run(
    map<string, map<uint32_t, nodeSrt> >::iterator startNodeIter,
    const map<uint16_t, string> & hapMap,
    const string& sampleType,
    const uint32_t& samplePloidy,
    const float& hapKmerCoverage,
    const unordered_map<uint16_t, tuple<uint16_t, uint16_t> >& hapIdxQRmap,
    map<uint32_t, nodeSrt>::iterator newStartNodeIterL,
    map<uint32_t, nodeSrt>::iterator newStartNodeIterR,
    const uint32_t& kmerLen,
    const uint32_t& haploidNum,
    const string& transitionProType,
    const bool& svGenotypeBool,
    const map<string, map<uint32_t, vector<string> > >& vcfInfoMap
) {
    string chromosome = startNodeIter->first;  // chromosome

    // Check if the chromosome is present in the VCF file
    auto findIter1 = vcfInfoMap.find(chromosome);
    if (findIter1 == vcfInfoMap.end()) {  // if not
        error_stream() << "'" << chromosome << "' does not exist in the VCF file." << endl;
        exit(1);
    }


    // Check if the iterator is out of range
    if (newStartNodeIterL == startNodeIter->second.end()) {
        warning_stream() << "the start iterator is pointing to the end -> " << chromosome << endl;
        return 0;
    }


    /* ************************************************** Haplotype selection ************************************************** */
    vector<uint16_t> topHapVec;  // Haplotypes screened by Dirichlet distribution
    unordered_map<uint16_t, double> hapIdxScoreMap;  // Likelihood of haplotype occurrence: map<hapIdx, possibility>
    haplotype_selection(
        chromosome,
        newStartNodeIterL,
        newStartNodeIterR,
        hapMap,
        haploidNum,
        topHapVec,
        hapIdxScoreMap
    );
    // Sort topHapVec in ascending order
    std::sort(topHapVec.begin(), topHapVec.end());


    /* ************************************************** 95% confidence interval for average coverage ************************************************** */
    /*
     To determine whether a k-mer is present in the Bloom filter but does not have a genotype of 0, we check if it falls within the 95% confidence interval of aveKmerCoverage.
     If the k-mer does fall within this interval, it is considered to be present in the genotype 0 haplotype of the current node; otherwise, it is not present.
    */
    double lower = 256.0f;
    double upper = -0.1f;
    GENOTYPE::calculate_poisson_interval(hapKmerCoverage, lower, upper);


    /* ************************************************** forward ************************************************** */
    vector<HMMScore> preHMMScoreVec;  // Result of previous node forward/backward algorithm
    uint32_t preNodeStart = 0;  // The start position of the previous node
    uint32_t preNodeEnd = 0;  // The ending position of the previous node
    // forward
    for (map<uint32_t, nodeSrt>::iterator iter1 = newStartNodeIterL; iter1 != newStartNodeIterR; iter1++) {  // map<nodeStart, nodeSrt>
        if (iter1->second.hapGtVec.size() <= 1) continue;  // If small than 1, skip the node

        uint32_t nodeStart = iter1->first;  // the starting position of the node
        uint32_t nodeEnd = nodeStart + iter1->second.seqVec[0].size() - 1;  // end position of the node

        // Check if only structural variants are genotyped
        if (svGenotypeBool) {
            auto findIter2 = findIter1->second.find(nodeStart);
            // Check if the chromosome is present in the VCF file
            if (findIter2 == findIter1->second.end()) {  // if not
                error_stream() << "'" << chromosome << ":" << nodeStart << "' does not exist in the VCF file." << endl;
                exit(1);
            }

            // Determine whether the length of REF or ALT is greater than 50
            if (findIter2->second[3].size() < 50 && findIter2->second[4].size() < 50) {
                continue;
            }
        }

        // hidden state
        vector<HHS> HHSStrVec = GENOTYPE::hidden_states(
            sampleType,
            samplePloidy,
            chromosome,
            nodeStart,
            startNodeIter,
            iter1->second,
            topHapVec,
            hapIdxQRmap,
            lower,
            upper,
            kmerLen,
            true
        );

        // The anerave coverage and vector of node k-mers, 2023/12/04
        float NodeAveKmerCoverage = hapKmerCoverage;

        debug_block() {
            debug_stream() << "start:" << nodeStart << endl;
            for (const auto& [hapVec, HiddenStatesVec, observableScore] : HHSStrVec) {
                if (hapVec.empty() || HiddenStatesVec.empty()) {
                    continue;
                }
                vector<uint16_t> hapVecTmp = hapVec;
                diagnostic_stream() << "hap:" << join(hapVecTmp, "/") << " h/c/f:\n";
                // h/c/f
                for (const auto& HiddenStates : HiddenStatesVec) {
                    diagnostic_stream() << setw(3) << +HiddenStates.h << "/" << +HiddenStates.c << "/" << +HiddenStates.f;
                }
                diagnostic_stream() << endl;
            }
        }

        // transition probability
        long double recombProb = 0.0L;  // Probability of recombination
        long double noRecombProb = 0.0L;  // Probability of non-recombination
        // Determine transition probability type
        if (transitionProType == "rec") {
            uint32_t nodeDistence = nodeStart - preNodeEnd;  // The distance from the previous node
            tie(recombProb, noRecombProb) = transition_probabilities(
                nodeDistence,
                hapMap
            );
        }

        // observation matrix
        GENOTYPE::observable_states(
            NodeAveKmerCoverage,
            HHSStrVec,
            iter1->second
        );

        debug_block() {
            debug_stream() << "start:" << nodeStart << endl;
            for (const auto& [hapVec, HiddenStatesVec, observableScore] : HHSStrVec) {
                if (hapVec.empty() || HiddenStatesVec.empty()) {
                    continue;
                }
                vector<uint16_t> hapVecTmp = hapVec;
                diagnostic_stream() << "hap:" << join(hapVecTmp, "/") << " observableStates:" << observableScore << endl;
            }
        }


        // Variable binding, used to modify the score of the forward algorithm in the node corresponding to nodeStart
        auto& HMMScoreVecTmp = startNodeIter->second.at(nodeStart).HMMScoreVec;
        forward(
            preHMMScoreVec,
            hapIdxScoreMap,
            recombProb,
            noRecombProb,
            HHSStrVec,
            HMMScoreVecTmp
        );

        debug_block() {
            debug_stream() << "start:" << nodeStart << endl;
            for (const auto& HMMScoreTmp : HMMScoreVecTmp) {
                diagnostic_stream() << "hap:";
                for (size_t i = 0; i < HMMScoreTmp.hapVec.size(); i++) {
                    if (i == 0) {
                        diagnostic_stream() << +HMMScoreTmp.hapVec[i];
                    } else {
                        diagnostic_stream() << "/" << +HMMScoreTmp.hapVec[i];
                    }
                }
                diagnostic_stream() << " Alpha:" << HMMScoreTmp.a << endl;
            }
        }

        // Reset the information of the previous node
        preNodeStart = nodeStart;
        preNodeEnd = nodeEnd;
        preHMMScoreVec = HMMScoreVecTmp;
    }


    /* ************************************************** backward ************************************************** */
    // variable zeroing
    vector<HMMScore>().swap(preHMMScoreVec);  // Result of previous node forward/backward algorithm
    preNodeStart = 0;  // The start position of the previous node
    preNodeEnd = 0;  // The ending position of the previous node
    for (std::map<uint32_t, nodeSrt>::reverse_iterator iter1 = std::map<uint32_t, nodeSrt>::reverse_iterator(newStartNodeIterR); iter1 != std::map<uint32_t, nodeSrt>::reverse_iterator(newStartNodeIterL); ++iter1) {
        if (iter1->second.hapGtVec.size() <= 1) continue;  // If small than 1, skip the node

        uint32_t nodeStart = iter1->first;  // the starting position of the node
        uint32_t nodeEnd = nodeStart + iter1->second.seqVec[0].size() - 1;  // end position of the node

        // Check if only structural variants are genotyped
        if (svGenotypeBool) {
            auto findIter2 = findIter1->second.find(nodeStart);
            // Check if the chromosome is present in the VCF file
            if (findIter2 == findIter1->second.end()) {  // if not
                error_stream() << "'" << chromosome << ":" << nodeStart << "' does not exist in the VCF file." << endl;
                exit(1);
            }

            // Determine whether the length of REF or ALT is greater than 50
            if (findIter2->second[3].size() < 50 && findIter2->second[4].size() < 50) {
                continue;
            }
        }

        // hidden state
        vector<HHS> HHSStrVec = GENOTYPE::hidden_states(
            sampleType,
            samplePloidy,
            chromosome,
            nodeStart,
            startNodeIter,
            iter1->second,
            topHapVec,
            hapIdxQRmap,
            lower,
            upper,
            kmerLen,
            false
        );

        // The anerave coverage and vector of node k-mers, 2023/12/04
        float NodeAveKmerCoverage = hapKmerCoverage;

        // transition probability
        long double recombProb = 0.0L;  // Probability of recombination
        long double noRecombProb = 0.0L;  // Probability of non-recombination
        // Determine transition probability type
        if (transitionProType == "rec") {
            uint32_t nodeDistence = preNodeStart - nodeEnd;  // The distance from the previous node
            tie(recombProb, noRecombProb) = transition_probabilities(
                nodeDistence,
                hapMap
            );
        }

        // observation matrix
        GENOTYPE::observable_states(
            NodeAveKmerCoverage,
            HHSStrVec,
            iter1->second
        );


        // Variable binding, used to modify the score of the backward algorithm in the node corresponding to nodeStart
        auto& HMMScoreVecTmp = startNodeIter->second.at(nodeStart).HMMScoreVec;
        backward(
            preHMMScoreVec,
            hapIdxScoreMap,
            recombProb,
            noRecombProb,
            HHSStrVec,
            HMMScoreVecTmp
        );

        debug_block() {
            for (const auto& HMMScoreTmp : HMMScoreVecTmp) {
                debug_stream() << "start:" << nodeStart << " genotype:";
                for (size_t i = 0; i < HMMScoreTmp.hapVec.size(); i++) {
                    if (i == 0) {
                        diagnostic_stream() << +HMMScoreTmp.hapVec[i];
                    } else {
                        diagnostic_stream() << "/" << +HMMScoreTmp.hapVec[i];
                    }
                }
                diagnostic_stream() << " Beta:" << HMMScoreTmp.b << endl;
            }
        }

        // Reset the information of the previous node
        preNodeStart = nodeStart;
        preNodeEnd = nodeEnd;
        preHMMScoreVec = HMMScoreVecTmp;
    }

    /* ************************************************** posterior ************************************************** */
    for (map<uint32_t, nodeSrt>::iterator iter1 = newStartNodeIterL; iter1 != newStartNodeIterR; iter1++) {  // map<nodeStart, nodeSrt>
        if (iter1->second.hapGtVec.size() <= 1) continue;  // If small than 1, skip the node

        // Check if only structural variants are genotyped
        if (svGenotypeBool) {
            auto findIter2 = findIter1->second.find(iter1->first);
            // Check if the chromosome is present in the VCF file
            if (findIter2 == findIter1->second.end()) {  // if not
                error_stream() << "'" << chromosome << ":" << iter1->first << "' does not exist in the VCF file." << endl;
                exit(1);
            }

            // Determine whether the length of REF or ALT is greater than 50
            if (findIter2->second[3].size() < 50 && findIter2->second[4].size() < 50) {
                continue;
            }
        }

        // Calculate and store the result in a local variable
        posterior(iter1->first, &(iter1->second), topHapVec);
    }

    return 0;
}


/**
 * @author zezhen du
 * @date 2023/12/13
 * @version v1.0
 * @brief haplotype selection
 *
 * @param chromosome            chromosome
 * @param newStartNodeIterL     thread left iterator
 * @param newStartNodeIterR     thread right iterator
 * @param hapMap                haplotype information
 * @param haploidNum            the haploid number for genotyping
 * @param topHapVec             Haplotype index for final screening in this block
 * @param hapIdxScoreMap        Likelihood of haplotype occurrence: map<hapIdx, possibility>
 *
 * @return void
**/
void GENOTYPE::haplotype_selection(
    const string& chromosome,
    const map<uint32_t, nodeSrt>::iterator& newStartNodeIterL,
    const map<uint32_t, nodeSrt>::iterator& newStartNodeIterR,
    const map<uint16_t, string>& hapMap,
    const uint32_t haploidNum,
    vector<uint16_t>& topHapVec,
    unordered_map<uint16_t, double>& hapIdxScoreMap
) {
    // If the number of haplotypes is less than haploidNum, skip screening
    if (hapMap.size() <= haploidNum) {
        for (const auto& pair : hapMap) {
            topHapVec.push_back(pair.first);
        }
    }

    // k-mer count of all haplotypes
    vector<uint32_t> hapKmerCountVec(hapMap.size(), 0);

    for (map<uint32_t, nodeSrt>::iterator nodeIter = newStartNodeIterL; nodeIter != newStartNodeIterR; nodeIter++) {  // map<nodeStart, nodeSrt>

        if (nodeIter->second.hapGtVec.size() == 1) {continue;}  // If only 0, skip the node

        // Traverse all nodes kmer
        for (const auto& GraphKmerHashHapStrMapIter : nodeIter->second.GraphKmerHashHapStrMapIterVec) {

            // k-mer coverage and frequence
            const uint8_t& kmerCov = GraphKmerHashHapStrMapIter->second.c;
            const uint8_t& kmerFre = GraphKmerHashHapStrMapIter->second.f;

            // if it is 0, skip the k-mer
            // if (kmerCov == 0 || kmerFre > 1) {continue;}
            if (kmerCov <= 1 || kmerFre > 1) {continue;}  // 2023/09/27

            //  record the k-mer frequency of each haplotype
            // haplotype information
            vector<bitset<8> > bitsVector;
            for (const auto& hapBit : GraphKmerHashHapStrMapIter->second.BitVec) {
                bitsVector.push_back(hapBit);
            }

            // haplotype
            for (const auto& [hapIdx, _] : hapMap) {  // map<hapIdx, hapName>

                uint16_t quotient1 = DIVIDE_BY_8(hapIdx);  // Quotient
                uint16_t remainder1 = GET_LOW_3_BITS(hapIdx);  // get remainder

                // If the haplotype contains the k-mer then add the coverage of the k-mer
                if (bitsVector[quotient1][remainder1]) {
                    hapKmerCountVec[hapIdx] += kmerCov;
                }
            }
        }
    }

    // The Dirichlet distribution calculates the probability of occurrence of each haplotype
    HaplotypeSelect HaplotypeSelectClass(hapKmerCountVec);
    HaplotypeSelectClass.calculate_sparsity();
    HaplotypeSelectClass.generate_sparse_frequency_vector();
    hapIdxScoreMap = HaplotypeSelectClass.get_top_indices(haploidNum);  // map<hapIdx, possibility>
    if (topHapVec.empty()) {
        topHapVec = HaplotypeSelectClass.mTopHapVec;
    }

    debug_block() {
        std::lock_guard<std::mutex> mtx_locker(genotypeLogMutex);
        debug_stream() << "Haplotype selection results for " << chromosome << "-" << newStartNodeIterL->first << ":";
        for (uint16_t i = 0; i < topHapVec.size(); i++) {
            diagnostic_stream() << (i == 0 ? " " : ", ") << topHapVec[i];
        }
        diagnostic_stream() << endl;
    }
}


/**
 * @author zezhen du
 * @date 2023/12/04
 * @version v1.0
 * @brief Hidden states
 *
 * @param sampleType          specify the genotype of the sample genome (hom/het)
 * @param samplePloidy        sample ploidy
 * @param chromosome          chromosome
 * @param nodeStart           Node start position
 * @param startNodeIter       node iterator, map<string, map<uint32_t, nodeSrt> >
 * @param node                node information, output by construct
 * @param topHapVec           The haplotype finally screened out by the block
 * @param hapIdxQRmap         map<hapIdx, tuple<quotient, remainder> >
 * @param lower               95% confidence interval for average coverage
 * @param upper               95% confidence interval for average coverage
 * @param kmerLen
 * @param filter              Whether to filter GraphKmerHashHapStrMapIterVec
 *
 * @return HHSStrVec          vector<HHS>
**/
vector<HHS> GENOTYPE::hidden_states(
    const string& sampleType,
    const uint32_t& samplePloidy,
    const string& chromosome,
    const uint32_t& nodeStart,
    map<string, map<uint32_t, nodeSrt> >::iterator startNodeIter,
    nodeSrt& node,
    const vector<uint16_t>& topHapVec,
    const unordered_map<uint16_t, tuple<uint16_t, uint16_t> >& hapIdxQRmap,
    const double& lower,
    const double& upper,
    const uint32_t& kmerLen,
    bool filter
) {
    // all haplotype combinations
    vector<HHS> HHSStrVec;  // vector<HHS>

    // Traverse all node k-mer, construct hidden state
    vector<unordered_map<uint64_t, kmerCovFreBitVec>::const_iterator> GraphKmerHashHapStrMapIterVec;  // Iterator pointing to mGraphKmerHashHapStrMap, vector<iter>

    // Genotype information for each haplotype at this locus: vector<GT>
    const vector<uint16_t>& hapGtVec = node.hapGtVec;

    // Determine whether the haplotype needs to rebuild the k-mers index
    map<uint16_t, uint32_t> hapNeedIdxNumMap;  // map<hapIdx, number>, The number of HS similar to 2/0/2


    /* ============================================ Hidden states ============================================ */

    // Build a hidden matrix
    uint16_t maxHapIdx = hapIdxQRmap.size() - 1;  // Maximum haplotype index
    vector<vector<uint16_t> > ComHapVec = increment_vector(topHapVec, sampleType, samplePloidy, maxHapIdx);
    for (const auto& hapVec : ComHapVec) {
        HHS HHSStr;
        // Record haplotypes combined into hapVec
        HHSStr.hapVec = hapVec;
        HHSStrVec.push_back(HHSStr);
    }

    // All k-mer information of this node
    for (const auto& GraphKmerHashHapStrMapIter : node.GraphKmerHashHapStrMapIterVec) {  // vector<iter>
        // k-mer information
        const uint8_t& c = GraphKmerHashHapStrMapIter->second.c;
        const uint8_t& f = GraphKmerHashHapStrMapIter->second.f;
        const vector<int8_t>& graphHapBit = GraphKmerHashHapStrMapIter->second.BitVec;

        int lastBit = construct_index::get_bit(graphHapBit.back(), 7);

        vector<bitset<8> > graphBitsVector;

        for (const auto& hapBit : graphHapBit) {
            graphBitsVector.push_back(hapBit);
        }

        // Traverse topHapVec to check whether the k-mer frequency is greater than 1
        if (filter) {
            uint64_t kmerFrq = 0;
            for (const auto& hapIdx : topHapVec) {  // vector<hapIdx>
                kmerFrq += graphBitsVector[get<0>(hapIdxQRmap.at(hapIdx))][get<1>(hapIdxQRmap.at(hapIdx))];
            }

            // If the frequency is 0, skip the k-mer
            if (kmerFrq == 0) {continue;}

            // Record the k-mer
            GraphKmerHashHapStrMapIterVec.push_back(GraphKmerHashHapStrMapIter);
        } else {
            // Record the k-mer
            GraphKmerHashHapStrMapIterVec.push_back(GraphKmerHashHapStrMapIter);
        }

        // Merge k-mer information into HHSStrVec
        for (HHS& HHSStr : HHSStrVec) {  // vector<HHS>

            // Temporary HS structure
            HS HSStr;
            uint8_t& h = HSStr.h;
            HSStr.c = c;

            for (const auto& hapIdx : HHSStr.hapVec) {  // vector<hapIdx>

                const auto& QR = hapIdxQRmap.at(hapIdx);

                // If the k-mer does fall within this interval, it is considered to be present in the genotype 0 haplotype of the current node; otherwise, it is not present.
                uint8_t hTmp = (lastBit == 1 && hapGtVec[hapIdx] == 0 && c >= lower && c <= upper) ? 1 : graphBitsVector[get<0>(QR)][get<1>(QR)];
                h += hTmp;

                // Check if the haplotype truly contains the k-mer at the current node, as it may be present in another node for the haplotype.
                if (hTmp > 0 && c < lower && f >= 2) {  // 1/0/2; 2/0/2
                    // Record the haplotype
                    auto emplacedValue = hapNeedIdxNumMap.emplace(hapIdx, 0).first;
                    emplacedValue->second++;
                }
            }

            // frequency
            uint8_t frequency = f;
            if (lastBit == 1 && frequency == 1) {
                ++frequency;
            }
            HSStr.f = frequency;

            // Record in the HiddenStatesVec of the haplotype combination
            HHSStr.HiddenStatesVec.push_back(move(HSStr));
        }
    }

    /* ============================================ Determine whether the haplotype needs to rebuild the k-mers index ============================================ */
    if (!hapNeedIdxNumMap.empty()) {

        // k-mers index
        unordered_map<uint16_t, unordered_set<uint64_t> > hapKmerHashSetMap;  // map<hapIdx, set<kmerHash> >

        const auto& seqVec = node.seqVec;  // Store sequence information of query: vector<seq>

        for (const auto& [hapIdx, _] : hapNeedIdxNumMap) {  // map<hapIdx, number>
            uint16_t gt = hapGtVec[hapIdx];

            // Check if the array is out of bounds
            if (gt >= seqVec.size()) {
                error_stream() << "Node '"<< chromosome << "-" << nodeStart << "' does not contain sequence information for haplotype " << gt << "." << endl;
                exit(1);
            }
            // Get ALT sequence
            string seqTmp = seqVec[gt];

            // Sequence with upstream and downstream 1 k-mer sequence
            pair<string, string> upDownSeq = construct_index::find_node_up_down_seq(
                hapIdx,
                gt,
                seqTmp,
                kmerLen - 1,
                startNodeIter->second.find(nodeStart),
                startNodeIter->second
            );

            seqTmp = upDownSeq.first + seqTmp + upDownSeq.second;  // Add upstream and downstream sequences

            // k-mer indexing
            unordered_set<uint64_t> hashSet = kmerBit::kmer_sketch_genotype(seqTmp, kmerLen);
            hapKmerHashSetMap[hapIdx] = hashSet;
        }

        // Update the bitmap of the node
        uint32_t HiddenStatesStrVecIdx = 0;

        for (auto& GraphKmerHashHapStrMapIter : GraphKmerHashHapStrMapIterVec) {  // All k-mer information of this node
            const uint64_t& kmerHash = GraphKmerHashHapStrMapIter->first;
            const uint8_t& c = GraphKmerHashHapStrMapIter->second.c;
            const uint8_t& f = GraphKmerHashHapStrMapIter->second.f;
            const vector<int8_t>& graphHapBit = const_cast<vector<int8_t>&>(GraphKmerHashHapStrMapIter->second.BitVec);

            // When c is greater than 0 or f is equal to 1 , skip
            if (c > lower || f <= 1) {HiddenStatesStrVecIdx++; continue;}

            int lastBit = construct_index::get_bit(graphHapBit.back(), 7);

            vector<bitset<8> > graphBitsVector;

            for (const auto& hapBit : graphHapBit) {
                graphBitsVector.push_back(hapBit);
            }

            // Merge k-mer information into HHSStrVec
            for (HHS& HHSStr : HHSStrVec) {  // vector<HHS>

                // Temporary HS structure
                HS& HSStr = HHSStr.HiddenStatesVec[HiddenStatesStrVecIdx];
                uint8_t& h = HSStr.h;

                for (const auto& hapIdx : HHSStr.hapVec) {  // vector<hapIdx>

                    const auto& QR = hapIdxQRmap.at(hapIdx);

                    // If the k-mer does fall within this interval, it is considered to be present in the genotype 0 haplotype of the current node; otherwise, it is not present.
                    uint8_t hTmp = (lastBit == 1 && hapGtVec[hapIdx] == 0 && c >= lower && c <= upper) ? 1 : graphBitsVector[get<0>(QR)][get<1>(QR)];

                    // Iterator of haplotype
                    auto hapIdxFindIter = hapKmerHashSetMap.find(hapIdx);

                    // If neither hap1is in the hapKmerHashSetMap, skip the loop
                    if (hapIdxFindIter == hapKmerHashSetMap.end() || hTmp == 0) {continue;}

                    // If haplotype does not contain the k-mer, subtract 1 from h
                    if (hTmp == 1 && hapIdxFindIter !=  hapKmerHashSetMap.end() && hapIdxFindIter->second.find(kmerHash) == hapIdxFindIter->second.end()) {
                        if (h >= 1) {h--;}
                    }
                }
            }

            // Index increment
            HiddenStatesStrVecIdx++;
        }
    }

    // Node's k-mer reassignment
    if (filter) {
        node.GraphKmerHashHapStrMapIterVec = GraphKmerHashHapStrMapIterVec;
    }

    return HHSStrVec;
}


/**
 * @author zezhen du
 * @brief Gets the combination of all haplotypes
 *
 * @param hapVec        Vector of haplotypes
 * @param sampleType    specify the genotype of the sample genome (hom/het)
 * @param samplePloidy  sample ploidy (2-8) [2]
 * @param maxHapIdx     Maximum haplotype index
 *
 * @return ComHapVec
**/
vector<vector<uint16_t> > GENOTYPE::increment_vector(
    const vector<uint16_t>& hapVec,
    const string& sampleType,
    const uint32_t& samplePloidy,
    const uint16_t& maxHapIdx
) {
    // combination of haplotype name
    vector<vector<uint16_t> > ComHapVec;

    /* ----------------------------------------------------------- Polyploidy ----------------------------------------------------------- */
    // Polyploidy, sample haplotype combination
    if (samplePloidy > 2) {
        // sample haplotype
        for (const auto& hap : hapVec) {
            vector<uint16_t> hapVecTmp(samplePloidy);

            // If it is the reference genome, then all are 0
            if (hap == 0) {
                hapVecTmp.assign(samplePloidy, 0);
            } else {
                int32_t quotient = ceil(hap / (float) samplePloidy);
                uint16_t firstHap = (quotient - 1) * samplePloidy + 1;

                iota(hapVecTmp.begin(), hapVecTmp.end(), firstHap);

                // Ensure haplotype index greater than maxHapIdx are set to 0
                for (auto& val : hapVecTmp) {
                    if (val > maxHapIdx) val = 0;
                }
            }
            ComHapVec.push_back(std::move(hapVecTmp));
        }

        // sort and deduplication
        std::set<std::vector<uint16_t> > ComHapVecSet(ComHapVec.begin(), ComHapVec.end());
        ComHapVec.assign(ComHapVecSet.begin(), ComHapVecSet.end());

        return ComHapVec;
    }


    /* ----------------------------------------------------------- diploid ----------------------------------------------------------- */
    // number of haplotype
	uint32_t hapNum = hapVec.size() - 1;

    // combination of haplotype index (selected vector)
	vector<vector<uint32_t> > hapIdxVecIdxVec;

	for (uint32_t hapIdx = 0; hapIdx < hapVec.size(); hapIdx++) {
        // homozygous
		std::vector<uint32_t> vec(samplePloidy, hapIdx);
		hapIdxVecIdxVec.push_back(vec);

        // if the sample is homozygous, the next loop proceeds
		if (sampleType == "hom") continue;

		auto minElement = std::min_element(vec.begin() + 1, vec.end());
		while (*minElement < hapNum) {
			uint32_t index = vec.size() - 1;
			while (vec[index] == hapNum) {
				vec[index] = *minElement + 1;
				index--;
			}
			vec[index]++;

			hapIdxVecIdxVec.push_back(vec);

			minElement = std::min_element(vec.begin() + 1, vec.end());
		}
	}

    // combination of haplotype name
    ComHapVec.reserve(hapIdxVecIdxVec.size());

	for (const auto& hapIdxVec : hapIdxVecIdxVec) {
		vector<uint16_t> hapVecTmp;
        hapVecTmp.reserve(hapIdxVec.size());
		for (const auto& hapIdx : hapIdxVec) {
			hapVecTmp.push_back(hapVec[hapIdx]);
		}
		ComHapVec.push_back(move(hapVecTmp));
	}

	return ComHapVec;
}


/**
 * @author zezhen du
 * @brief Calculate the upper and lower limits of the Poisson distribution
 *
 * @param lambda
 * @param lower      lower limit
 * @param upper      upper limit
 *
 * @return void
**/
void GENOTYPE::calculate_poisson_interval(const double& lambda, double& lower, double& upper) {
    // Calculate the standard deviation
    double stdDev = std::sqrt(lambda);

    // Calculate the upper limit
    upper = lambda + 1.96 * stdDev;

    // Calculate the lower limit
    lower = lambda - 1.96 * stdDev;
}

/**
 * @author zezhen du
 * @date 2023/07/29
 * @version v1.0
 * @brief Transition probabilities
 *
 * @param nodeDistence   distance between nodes
 * @param hapMap         Haplotype information, output by construct
 *
 * @return pair<long double, long double>   recombProb, noRecombProb
**/
pair<long double, long double> GENOTYPE::transition_probabilities(const uint32_t & nodeDistence, const map<uint16_t, string> & hapMap)
{
    // transition probability
    double effectivePopulationSize = 1e-05;  // effective population size
    uint16_t populationSize = hapMap.size();  // population size
    double recombRate = 1.26;  // recombination rate
    long double distance = nodeDistence * 0.000004L * ((long double) recombRate) * effectivePopulationSize;  // d
    long double recombProb = (1.0L - exp_ld(-distance / (long double) populationSize) )* (1.0L / (long double) populationSize);
    long double noRecombProb = exp_ld(-distance / (long double) populationSize) + recombProb;
    return make_pair(recombProb, noRecombProb);  // Returns the probabilities of recombination and nonrecombination
}


/**
 * @author zezhen du
 * @date 2023/09/06
 * @version v1.0
 * @brief Observable states
 *
 * @param aveKmerCoverage      Average kmer coverage
 * @param HHSStrVec            All hidden states of node, output by hidden_states
 * @param node                 All information about node
 *
 * @return void
**/
void GENOTYPE::observable_states(
    const float & aveKmerCoverage,
    vector<HHS>& HHSStrVec,
    nodeSrt & node
) {
    // 95% confidence interval for aveKmerCoverage
    double lower = 256.0f;
    double upper = -0.1f;
    GENOTYPE::calculate_poisson_interval(aveKmerCoverage, lower, upper);

    /* ============================================ Calculate the observation matrix ============================================ */
    for (auto& HHSStr : HHSStrVec) {
        auto& result = HHSStr.observableScore;  // save result
        result = 1.0L;  // The initial score is 1

        for (const auto& HiddenStatesStr : HHSStr.HiddenStatesVec) {  // vector<HS>
            uint8_t h = HiddenStatesStr.h;  // k-mer hidden state
            uint8_t c = HiddenStatesStr.c;  // k-mer coverage
            uint8_t f = HiddenStatesStr.f;  // k-mer frequency

            // Most likely k-mer frequency
            find_most_likely_depth(h, c, f, aveKmerCoverage, lower, upper);

            if (h == 0) {
                debug_stream() << join(HHSStr.hapVec, "/") << ": " << +h << " " << aveKmerCoverage << " " << +c << " " << geometric(get_error_param(aveKmerCoverage), c) << " " << result << endl;

                result *= geometric(get_error_param(aveKmerCoverage), c);
            } else {
                debug_stream() << join(HHSStr.hapVec, "/") << ": " << +h << " " << aveKmerCoverage << " " << +c << " " << poisson(aveKmerCoverage * h, c) << " " << result << endl;

                result *= poisson(aveKmerCoverage * h, c);
            }
        }
    }
}

/**
 * @author zezhen du
 * @date 2022/12/23
 * @version v1.0
 * @brief poisson
 *
 * @param mean         average k-mer coverage of nodes
 * @param value        k-mer coverage
 *
 * @return poisson
**/
long double GENOTYPE::poisson(
    long double mean,
    uint8_t value
) {
    long double sum = 0.0L;
    int v = (int) value;
    for (size_t i = 1; i <= value; ++i) sum += log(i);
    long double log_val = -mean + v * log_ld(mean) - sum;
    return exp_ld(log_val);
}

/**
 * @author zezhen du
 * @date 2022/12/23
 * @version v1.0
 * @brief get_error_param
 *
 * @param aveKmerCoverage         Average coverage of k-mer
 *
 * @return Correct rate
**/
double GENOTYPE::get_error_param(double aveKmerCoverage)
{
    double cn0;
    if (aveKmerCoverage < 10.0) {
        cn0 = 0.99;
    } else if (aveKmerCoverage < 20) {
        cn0 = 0.95;
    } else if (aveKmerCoverage < 40) {
        cn0 = 0.9;
    } else {
        cn0 = 0.8;
    }
    return cn0;
}

/**
 * @author zezhen du
 * @date 2022/12/23
 * @version v1.0
 * @brief geometric, the return state when the hidden state is 0
 *
 * @param p         Correct rate, output by get_error_param
 * @param value     coverage
 *
 * @return geometric
**/
// long double GENOTYPE::geometric(long double p, uint8_t value) {
//     // return pow(1.0L - p, value)*p;
//     return pow(1.0L - p, value/2)*p;
// }


/**
 * The Bayes formula is as follows:
 * P(p|data) = P(data|p) * P(p) / P(data)

 * Among them:
 * P(p|data) Is a posterior probability, representing the probability distribution given the data;
 * P(data|p) Is the likelihood function, which represents the probability of observing the data given the accuracy rate p;
 * P(p) Is the prior probability, which represents the prior belief of the correct rate p;
 * P(data) Is a standardized constant used to ensure that the sum of the posterior probabilities is 1.
**/

// Posterior probability calculation
long double GENOTYPE::geometric(long double p, uint8_t value) {
    long double prior_prob = prior(p);
    long double likelihood_prob = likelihood(p, value);

    // Calculate the posterior probability
    long double posterior_prob = (likelihood_prob * prior_prob);

    return posterior_prob;
}

// Prior probability distribution function (normal distribution)
long double GENOTYPE::prior(long double p) {
    long double mean = 0.5; // The mean of the normal distribution
    long double variance = 0.05; // Variance of the normal distribution
    long double prior_prob = (1 / (std::sqrt(2 * M_PI * variance))) * exp_ld(-std::pow(p - mean, 2) / (2 * variance));
    return prior_prob;
}

// Likelihood function
long double GENOTYPE::likelihood(long double p, uint8_t value) {
    // Use the binomial distribution as the likelihood function
    long double q = 1.0 - p; // The probability of reading as sequencing error
    // long double likelihood = (std::pow(q, value/4)) * (std::pow(p, (1 - value)));  // 2023/09/14 -> better for plant's genomes
    long double likelihood = (powi_ld(q, value)) * (powi_ld(p, (1 - value)));  // 2023/09/14 -> better for plant's and animal's genomes
    return likelihood;
}

/**
 * @author zezhen du
 * @date 2023/12/04
 * @brief find_most_likely_depth
 *
 * @param h                   hidden state
 * @param c                   k-mer coverage
 * @param f                   k-mer frequency
 * @param aveKmerCoverage     Average depth
 * @param lower               95% confidence interval for average coverage
 * @param upper               95% confidence interval for average coverage
 *
 * @return void
**/
void GENOTYPE::find_most_likely_depth(
    const uint8_t& h,
    uint8_t& c,
    const uint8_t& f,
    const float& aveKmerCoverage,
    const double& lower,
    const double& upper
) {
    // 2023/12/04 - ho
    if (f == 1) {  // h/c/f 2/21/1 21
        return;
    } else {
        if (h > 0 && c > (aveKmerCoverage * h)) {  // h/c/f 2/46/2 23 -> 2/23/2.   h/c/f 1/46/2 23 -> 2/11.5/2.
            c = aveKmerCoverage * h;
        } else if (h == 0 && c > aveKmerCoverage) {  // h/c/f 0/60/2 23 -> 0/0/2  2023/09/14 -> better for plant genomes
            c = (f > ((float)c / upper)) ? 0 : c / (float)f;
        } else if (h == 0 && c <= aveKmerCoverage) {  // h/c/f 0/11/2 21 -> 0/5.5/2  2023/09/14 -> better for plant genomes
            c /= (float)f;
        } else {
            return;
        }
    }
}

/**
 * @author zezhen du
 * @date 2023/11/29
 * @version v1.0
 * @brief forward algorithm
 *
 * @param preHMMScoreVec        Alpha of previous state
 * @param hapIdxScoreMap        Likelihood of haplotype occurrence: map<hapIdx, possibility>
 * @param recombProb            probability of recombination
 * @param noRecombProb          Probability of non-recombination
 * @param HHSStrVec             observation matrix
 * @param HMMScoreVec           Alpha of this state
 *
 * @return void
**/
void GENOTYPE::forward(
    const vector<HMMScore>& preHMMScoreVec,
    const unordered_map<uint16_t, double>& hapIdxScoreMap,
    const long double& recombProb,
    const long double& noRecombProb,
    const vector<HHS>& HHSStrVec,
    vector<HMMScore>& HMMScoreVec
)
{
    vector<long double> alphaVecTmp;  // Temporary storage
    long double alphaSumTmp = 0.0L;  // Temporary storage

    for (const auto& [hapVec, HiddenStatesVec, observableScore] : HHSStrVec) {
        if (hapVec.empty() || HiddenStatesVec.empty()) {
            continue;
        }

        int32_t hapNum = hapVec.size();  // Number of haplotypes

        long double result = 0.0L;  // save result

        if (preHMMScoreVec.empty()) {  // If the first node
            result += observableScore;
        }
        else {  // not the first node
            for (const auto& HMMScoreTmp : preHMMScoreVec) {  // vector<HMMScore>
                // haplotype frequency
                if (recombProb == 0.0L && noRecombProb == 0.0L) {
                    long double resultTmp = HMMScoreTmp.a * observableScore;  // temporary score
                    for (const auto hapIdx : hapVec) {
                        auto findIter = hapIdxScoreMap.find(hapIdx);
                        if (findIter == hapIdxScoreMap.end()) {
                            error_stream() << "'" << hapIdx << "' does not exist in 'hapIdxScoreMap'." << endl;
                            exit(1);
                        }
                        resultTmp *= findIter->second;
                    }

                    // score
                    result += resultTmp;
                } else {  // recombination rate
                    // Calculate the number of intersects
                    vector<uint16_t> intersection;
                    std::set_intersection(hapVec.begin(), hapVec.end(),
                                        HMMScoreTmp.hapVec.begin(), HMMScoreTmp.hapVec.end(),
                                        std::back_inserter(intersection));

                    int32_t noRecombNum = intersection.size();  // Number of noRecomb
                    int32_t recombNum = hapNum - noRecombNum;  // Number of recomb

                    // score
                    result += HMMScoreTmp.a * powi_ld(noRecombProb, noRecombNum)  * powi_ld(recombProb, recombNum) * observableScore;
                }
            }
        }

        alphaVecTmp.push_back(result);
        alphaSumTmp += result;
    }

    // Standardize to prevent the value from being too small and return to zero
    if (alphaSumTmp > 0.0L) {
        transform(alphaVecTmp.begin(), alphaVecTmp.end(), alphaVecTmp.begin(), bind(divides<long double>(), placeholders::_1, alphaSumTmp));
    } else {
        long double uniform = 1.0L / (long double) alphaVecTmp.size();
        transform(alphaVecTmp.begin(), alphaVecTmp.end(), alphaVecTmp.begin(), [uniform](long double c) -> long double {return uniform;});
    }

    // index
    HMMScoreVec.resize(alphaVecTmp.size());
    uint32_t indexTmp = 0;
    for (const auto& [hapVec, HiddenStatesVec, observableScore] : HHSStrVec) {
        if (hapVec.empty() || HiddenStatesVec.empty()) {
            continue;
        }

        HMMScoreVec[indexTmp].a = alphaVecTmp[indexTmp];
        HMMScoreVec[indexTmp].hapVec = hapVec;
        indexTmp++;
    }
}


/**
 * @author zezhen du
 * @date 2023/11/29
 * @version v1.0
 * @brief backward algorithm
 *
 * @param preHMMScoreVec        Beta of previous state
 * @param hapIdxScoreMap        Likelihood of haplotype occurrence: map<hapIdx, possibility>
 * @param recombProb            probability of recombination
 * @param noRecombProb          Probability of non-recombination
 * @param HHSStrVec             observation matrix
 * @param HMMScoreVec           Beta of this state
 *
 * @return void
**/
void GENOTYPE::backward(
    const vector<HMMScore>& preHMMScoreVec,
    const unordered_map<uint16_t, double>& hapIdxScoreMap,
    const long double& recombProb,
    const long double& noRecombProb,
    const vector<HHS>& HHSStrVec,
    vector<HMMScore>& HMMScoreVec
)
{
    vector<long double> betaVecTmp;  // Temporary storage
    long double betaSumTmp = 0.0L;  // Temporary storage

    for (const auto& [hapVec, HiddenStatesVec, observableScore] : HHSStrVec) {
        if (hapVec.empty() || HiddenStatesVec.empty()) {
            continue;
        }

        int32_t hapNum = hapVec.size();  // Number of haplotypes

        long double result = 0.0L;  // save result

        if (preHMMScoreVec.empty()) {  // If the first node
            result += observableScore;
        }
        else {  // not the first node
            for (const auto& HMMScoreTmp : preHMMScoreVec) {  // vector<HMMScore>
                // haplotype frequency
                if (recombProb == 0.0L && noRecombProb == 0.0L) {
                    long double resultTmp = HMMScoreTmp.b * observableScore;  // temporary score
                    for (const auto hapIdx : hapVec) {
                        auto findIter = hapIdxScoreMap.find(hapIdx);
                        if (findIter == hapIdxScoreMap.end()) {
                            error_stream() << "'" << hapIdx << "' does not exist in 'hapIdxScoreMap'." << endl;
                            exit(1);
                        }
                        resultTmp *= findIter->second;
                    }

                    // score
                    result += resultTmp;
                } else {  // recombination rate
                    // Calculate the number of intersects
                    vector<uint16_t> intersection;
                    std::set_intersection(hapVec.begin(), hapVec.end(),
                                        HMMScoreTmp.hapVec.begin(), HMMScoreTmp.hapVec.end(),
                                        std::back_inserter(intersection));

                    int32_t noRecombNum = intersection.size();  // Number of noRecomb
                    int32_t recombNum = hapNum - noRecombNum;  // Number of recomb

                    // score
                    result += HMMScoreTmp.b * powi_ld(noRecombProb, noRecombNum) * powi_ld(recombProb, recombNum) * observableScore;
                }
            }
        }

        betaVecTmp.push_back(result);
        betaSumTmp += result;
     }

    // Standardize to prevent the value from being too small and return to zero
    if (betaSumTmp > 0.0L) {
        transform(betaVecTmp.begin(), betaVecTmp.end(), betaVecTmp.begin(), bind(divides<long double>(), placeholders::_1, betaSumTmp));
    } else {
        long double uniform = 1.0L / (long double) betaVecTmp.size();
        transform(betaVecTmp.begin(), betaVecTmp.end(), betaVecTmp.begin(), [uniform](long double c) -> long double {return uniform;});
    }

    // index
    uint32_t indexTmp = 0;
    for (const auto& [hapVec, HiddenStatesVec, observableScore] : HHSStrVec) {
        if (hapVec.empty() || HiddenStatesVec.empty()) {
            continue;
        }

        HMMScoreVec[indexTmp].b = betaVecTmp[indexTmp];
        indexTmp++;
    }
}

/**
 * @author zezhen du
 * @date 2023/07/27
 * @version v1.0.1
 * @brief Posterior probability
 *
 * @param nodeStart         Starting position of the node
 * @param nodePtr           Pointer to the node
 * @param topHapVec         Haplotypes screened by Dirichlet distribution
 *
 * @return 0
**/
int GENOTYPE::posterior(
    uint32_t nodeStart,
    nodeSrt* nodePtr,
    vector<uint16_t>& topHapVec
) {
    if (nodePtr == nullptr) {return 0;}

    // Number of node-unique k-mers, UK
    uint8_t uniqueKmerNum = get_UK((*nodePtr).GraphKmerHashHapStrMapIterVec);

    // haplotype genotype information
    const auto& hapGtVec = (*nodePtr).hapGtVec;

    // map<hapIdx, tuple<k-mer Number, k-mer total coverage> >
    unordered_map<uint16_t, tuple<uint64_t, uint64_t> > hapIdxKmerInfoMap;

    for (const auto& GraphKmerHashHapStrMapIter : (*nodePtr).GraphKmerHashHapStrMapIterVec) {

        const vector<int8_t>& hapBitTmp = GraphKmerHashHapStrMapIter->second.BitVec;

        vector<bitset<8> > bitsVector;

        for (const auto& hapBit : hapBitTmp) {
            bitsVector.push_back(hapBit);
        }

        for (const auto& hapIdx : topHapVec) {  // vector<hapIdx>
            uint16_t quotient = DIVIDE_BY_8(hapIdx);  // Quotient
            uint16_t remainder = GET_LOW_3_BITS(hapIdx);  // get remainder

            auto it = hapIdxKmerInfoMap.find(hapIdx);

            if (bitsVector[quotient][remainder]) {
                if (it == hapIdxKmerInfoMap.end()) {
                    hapIdxKmerInfoMap[hapIdx] = {1, GraphKmerHashHapStrMapIter->second.c};
                } else {
                    ++get<0>(it->second);
                    get<1>(it->second) += GraphKmerHashHapStrMapIter->second.c;
                }
            } else if (it == hapIdxKmerInfoMap.end()) {
                hapIdxKmerInfoMap[hapIdx] = {0, 0};
            }
        }
    }


    /* ------------------------------------------------- Posterior probability ------------------------------------------------- */
    // denominator
    long double denominator = 0.0L;

    for (const auto& HMMScoreTmp : (*nodePtr).HMMScoreVec) {
        denominator += HMMScoreTmp.a * HMMScoreTmp.b;

        debug_block() {
            debug_stream() << "start:" << nodeStart << " haplotype:";
            for (const auto& hap : HMMScoreTmp.hapVec) {
                diagnostic_stream() << +hap << " ";
            }
            diagnostic_stream() << "genotype:";
            for (const auto& hap : HMMScoreTmp.hapVec) {
                diagnostic_stream() << +hapGtVec[hap] << " ";
            }
            diagnostic_stream() <<"alpha:" << HMMScoreTmp.a << " beta:" << HMMScoreTmp.b << " alpha*beta:" << HMMScoreTmp.a * HMMScoreTmp.b << endl;
        }
    }

    debug_stream() << "denominator: " << denominator << endl;

    // Record the sum probability of each genotype
    map<string, long double> genotypeProbabilitySumMap;  // map<genotype, probability>

    // First pass: calculate probability sums for each genotype
    for (const auto& HMMScoreTmp : (*nodePtr).HMMScoreVec) {
        long double posteriorScore = (HMMScoreTmp.a * HMMScoreTmp.b)/(long double)denominator;

        // Genotype information
        vector<string> genotypeVec;
        for (const auto& hap : HMMScoreTmp.hapVec) {
            genotypeVec.push_back(to_string(hapGtVec[hap]));
        }
        if (genotypeVec.empty()) continue;  // Skip empty genotypes
        std::sort(genotypeVec.begin(), genotypeVec.end());  // sort
        string genotypeStr = join(genotypeVec, "/");

        // Record the probability of each genotype
        genotypeProbabilitySumMap[genotypeStr] += posteriorScore;
    }

    // Find the genotype with the highest score
    string highestSumScoreGenotype;
    long double highestScore = -1.0;

    for (const auto& entry : genotypeProbabilitySumMap) {
        if (entry.second > highestScore) {
            highestScore = entry.second;
            highestSumScoreGenotype = entry.first;
        }
    }

    // Second pass: find the haplotype information for the highest scoring genotype
    auto& posteriorInfo = (*nodePtr).posteriorInfo;  // Posterior Probabilities
    long double maxPosteriorScore = 0.0L;  // Record the maximum posterior probability (highestSumScoreGenotype)

    for (const auto& HMMScoreTmp : (*nodePtr).HMMScoreVec) {
        long double posteriorScore = (HMMScoreTmp.a * HMMScoreTmp.b)/(long double)denominator;

        // Genotype information
        vector<string> genotypeVec;
        for (const auto& hap : HMMScoreTmp.hapVec) {
            genotypeVec.push_back(to_string(hapGtVec[hap]));
        }
        if (genotypeVec.empty()) continue;  // Skip empty genotypes
        std::sort(genotypeVec.begin(), genotypeVec.end());  // sort
        string genotypeStr = join(genotypeVec, "/");

        if (genotypeStr != highestSumScoreGenotype) continue;  // Only the highestSumScoreGenotype is retained


        posteriorInfo.probability = highestScore;  // Posterior probability

        if (maxPosteriorScore < posteriorScore) {
            maxPosteriorScore = posteriorScore;  //  maximum posterior probability

            posteriorInfo.hapVec = HMMScoreTmp.hapVec;  // haplotype information

            posteriorInfo.kmerNumVec.clear();  // The number of k-mers corresponding to the haplotype
            posteriorInfo.kmerAveCovVec.clear();  // // The k-mer average depth corresponding to the haplotype

            for (const auto& hapIdx : posteriorInfo.hapVec) {
                uint64_t kmerNum = get<0>(hapIdxKmerInfoMap[hapIdx]);
                float kmerAveCov = (kmerNum != 0) ? static_cast<float>(get<1>(hapIdxKmerInfoMap[hapIdx])) / (float)kmerNum : 0.0;
                posteriorInfo.kmerNumVec.push_back(kmerNum);
                posteriorInfo.kmerAveCovVec.push_back(kmerAveCov);
            }

            // Number of node-unique k-mers, UK
            posteriorInfo.uniqueKmerNum = uniqueKmerNum;
        }
    }

    // This node belongs exclusively to the current window.

    // Memory Deallocation
    vector<HMMScore>().swap((*nodePtr).HMMScoreVec);

    return 0;
}


/**
 * @author zezhen du
 * @date 2023/12/08
 * @version v1.0.1
 * @brief Number of node-unique k-mers, UK
 *
 * @param GraphKmerHashHapStrMapIterVec      Iterator pointing to mGraphKmerHashHapStrMap, vector<iter>
 *
 * @return uniqueKmerNum
**/
uint8_t GENOTYPE::get_UK(
    const vector<unordered_map<uint64_t, kmerCovFreBitVec>::const_iterator>& GraphKmerHashHapStrMapIterVec
) {
    uint8_t uniqueKmerNum = 0;

    for (const auto& GraphKmerHashHapStrMapIter : GraphKmerHashHapStrMapIterVec) {  // use structured bindings to access only the key
        if (GraphKmerHashHapStrMapIter->second.f > 1) continue;

        if (uniqueKmerNum < UINT8_MAX) uniqueKmerNum++;
    }
    return uniqueKmerNum;
}


/**
 * @author zezhen du
 * @date 2023/07/27
 * @version v1.0.1
 * @brief calculate Phred Scaled
 *
 * @param value       Posterior probability
 *
 * @return Phred Scaled
**/
double GENOTYPE::cal_phred_scaled(long double value) {
    return (value >= 1.0) ? 99 : (-10 * log10_ld(1.0 - value));
}


/**
 * @author zezhen du
 * @date 2023/07/12
 * @version v1.0
 * @brief save result
 *
 * @param GraphMap            construct_index output result, map<string, map<uint32_t, nodeSrt>>
 * @param vcfHead             the VCF file comment lines
 * @param vcfInfoMap          vcf information, for output
 * @param sampleName          sample name
 * @param outputFileName      output file information
 * @param minSupportingGQ     minimum site quality (GQ) value for genotype
 * @param threads             threads for BGZF compression
 *
 * @return 0
**/
int GENOTYPE::save(
    map<string, map<uint32_t, nodeSrt> > & GraphMap,
    string vcfHead,
    map<string, map<uint32_t, vector<string> > > & vcfInfoMap,
    const string& sampleName,
    const string & outputFileName,
    const float& minSupportingGQ,
    const uint32_t threads
) {
    stage_stream() << "Writing genotyped variants: " << outputFileName << '\n';

    std::stringstream oss;
    static const uint64_t CACHE_SIZE = 1024 * 1024 * 10;  // Cache size is 10mb
    // Format the output string with two decimal places
    oss << std::fixed << std::setprecision(1);

    // save the VCF file comment lines
    oss << vcfHead + "\t" + sampleName + "\n";

    // BGZF output (readable by gzip); blocks are compressed by up to max_bgzf_threads threads
    BgzfFile output = open_bgzf(outputFileName, "w", threads);
    if (!output) throw runtime_error("Cannot open output '" + outputFileName + "'.");
    auto write_buffer = [&]() {
        const string outTxt = oss.str();
        if (bgzf_write(output.get(), outTxt.data(), outTxt.size()) != static_cast<ssize_t>(outTxt.size())) {
            throw runtime_error("Cannot write gzip output '" + outputFileName + "'.");
        }
        // empty oss
        oss.str("");
        oss.clear();
    };

    for (const auto& [chromosome, startVcfInfoMap] : vcfInfoMap) {
        // Check if the chromosome is in the posterior probability table
        auto findIter1 = GraphMap.find(chromosome);
        if (findIter1 == GraphMap.end()) {
            continue;
        }

        for (const auto& [nodeStart, vcfInfo] : startVcfInfoMap) {
            // Check if the node is in the posterior probability table
            auto findIter2 = findIter1->second.find(nodeStart);
            if (findIter2 == findIter1->second.end()) {
                continue;
            }

            // Variable binding
            const auto& hapGtVec = findIter2->second.hapGtVec;

            // Check if it is in the posterior probability table, if yes, add the corresponding genotype, otherwise ./.
            const auto& posteriorInfo = findIter2->second.posteriorInfo;

            if (posteriorInfo.hapVec.size() > 0) {
                // genotyping result
                vector<string> gtTxtVec;
                for (size_t i = 0; i < posteriorInfo.hapVec.size(); i++) {
                    gtTxtVec.push_back(to_string(hapGtVec[posteriorInfo.hapVec[i]]));
                }

                // If the genotype is empty, skip this site
                if (all_of(gtTxtVec.begin(), gtTxtVec.end(), [](string c) { return c == "0" || c == "."; })) {
                    continue;
                }

                // Original information
                for (size_t i = 0; i < 9; i++) {
                    if (i == 0) {
                        oss << vcfInfo[i];
                    } else if (i < 8) {
                        if (i == 6) {  // FILTER
                            oss << "\tPASS";
                        } else {
                            oss << "\t" << vcfInfo[i];
                        }
                    } else if (i == 8) {
                        oss << "\t" << "GT:GQ:GPP:NAK:CAK:UK";
                    }
                }

                // Genotype quality (phred-scaled 1 - max(GPP)) (GQ)
                float GQ = cal_phred_scaled(posteriorInfo.probability);

                // missing site
                if (GQ < minSupportingGQ) {
                    std::fill(gtTxtVec.begin(), gtTxtVec.end(), ".");
                }

                // Genotype
                oss << "\t" << join(gtTxtVec, "/");

                // Genotype quality , Genotype posterior probabilities, Number of allele k-mers
                oss << ":" << GQ << ":"
                    << posteriorInfo.probability << ":"
                    << join(posteriorInfo.kmerNumVec, ",") << ":" ;

                // Coverage of allele k-mers
                for (size_t i = 0; i < posteriorInfo.kmerAveCovVec.size(); i++) {
                    if (i == 0) {
                        oss << posteriorInfo.kmerAveCovVec[i];
                    } else {
                        oss << "," << posteriorInfo.kmerAveCovVec[i];
                    }
                }

                // Number of node-unique k-mers, UK
                oss << ":" << +posteriorInfo.uniqueKmerNum << "\n";
            }

            // Check the buffer size, if it exceeds the maximum, write the buffer content to the file and empty the buffer
            if (oss.tellp() > CACHE_SIZE) write_buffer();
        }
    }

    if (oss.tellp() > 0) write_buffer();

    if (bgzf_close(output.release()) < 0) throw runtime_error("Cannot finish gzip output '" + outputFileName + "'.");
    log_stream() << "  - Output: " << outputFileName << '\n';

    return 0;
}
