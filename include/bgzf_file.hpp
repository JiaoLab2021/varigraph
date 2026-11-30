#pragma once

#include <fcntl.h>
#include <unistd.h>
#include <algorithm>
#include <cstdint>
#include <memory>
#include <stdexcept>
#include <string>
#include <htslib/bgzf.h>
#include <htslib/hfile.h>

using BgzfFile = std::unique_ptr<BGZF, decltype(&bgzf_close)>;

inline constexpr uint32_t max_bgzf_threads = 32;

inline BgzfFile open_bgzf(const std::string& path, const char* mode, const uint32_t threads) {
    const int fd = mode[0] == 'w' ? open(path.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0666) : open(path.c_str(), O_RDONLY);
    if (fd < 0) return BgzfFile(nullptr, &bgzf_close);
    hFILE* hfile = hdopen(fd, mode);
    if (!hfile) {
        close(fd);
        return BgzfFile(nullptr, &bgzf_close);
    }
    BgzfFile file(bgzf_hopen(hfile, mode), &bgzf_close);
    if (!file) {
        hclose_abruptly(hfile);
        return file;
    }
    const uint32_t bgzf_threads = std::min(threads, max_bgzf_threads);
    if (bgzf_threads > 1 && bgzf_mt(file.get(), bgzf_threads, 256) < 0) throw std::runtime_error("Cannot start BGZF threads for '" + path + "'.");
    return file;
}
