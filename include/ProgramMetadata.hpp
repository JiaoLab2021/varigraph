#pragma once

#include <algorithm>
#include <iterator>
#include <sstream>
#include <string>

namespace program {

inline constexpr const char* description = "Genotype diploid and polyploid samples using a pangenome graph.";
inline constexpr const char* version = "1.1-r3";
inline constexpr const char* build_date = "2026-11-24";
inline constexpr const char* author = "Zezhen Du";
inline constexpr const char* email = "dzz0539@gmail.com or dzz0539@163.com";

inline constexpr const char* version_note = "Reads and writes files through the bundled htslib, and makes GQ the same on Intel and AMD CPUs.";

inline std::string cmdline(int argc, char** argv) {
    std::ostringstream oss;
    std::copy(argv, argv + argc, std::ostream_iterator<const char*>(oss, " "));
    std::string s = oss.str();
    if (!s.empty() && s.back() == ' ')
        s.pop_back();
    return s;
}

}
