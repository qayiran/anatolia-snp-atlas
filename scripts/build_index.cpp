#include <algorithm>
#include <atomic>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <mutex>
#include <string>
#include <thread>
#include <unordered_map>
#include <vector>

static inline uint8_t encode_gt(const char* s, size_t len) {
    if (len == 2) {
        char a = s[0], b = s[1];
        if (a > b) std::swap(a, b);
        if ((a == '-' && b == '-') || (a == '0' && b == '0') || (a == 'N' && b == 'N')) return 0;
        if (a == 'A') {
            if (b == 'A') return 1;
            if (b == 'C') return 5;
            if (b == 'G') return 6;
            if (b == 'T') return 7;
        } else if (a == 'C') {
            if (b == 'C') return 2;
            if (b == 'G') return 8;
            if (b == 'T') return 9;
        } else if (a == 'G') {
            if (b == 'G') return 3;
            if (b == 'T') return 10;
        } else if (a == 'T' && b == 'T') {
            return 4;
        } else if (a == 'I' && b == 'I') {
            return 11;
        } else if (a == 'D' && b == 'D') {
            return 12;
        } else if (a == 'D' && b == 'I') {
            return 13;
        }
    } else if (len == 1) {
        char a = s[0];
        if (a == '-' || a == '0' || a == 'N') return 0;
    }
    return 14;
}

static uint64_t fnv1a_prefix(const char* data, size_t len) {
    uint64_t h = 14695981039346656037ULL;
    for (size_t i = 0; i < len; ++i) {
        h ^= static_cast<uint8_t>(data[i]);
        h *= 1099511628211ULL;
    }
    return h;
}

int main(int argc, char** argv) {
    if (argc < 5) {
        std::cerr << "Usage: build_index <samples_dir> <sample_list.txt> <out_genotypes.bin> <out_snp_meta.tsv> [threads]\n";
        return 1;
    }
    std::string samples_dir = argv[1];
    std::string list_path = argv[2];
    std::string out_bin = argv[3];
    std::string out_tsv = argv[4];
    int n_threads = (argc >= 6) ? std::max(1, std::atoi(argv[5])) : 16;

    std::vector<std::string> files;
    {
        std::ifstream in(list_path);
        std::string line;
        while (std::getline(in, line)) {
            if (!line.empty() && line.back() == '\r') line.pop_back();
            if (!line.empty()) files.push_back(line);
        }
    }
    const uint32_t n_samples = static_cast<uint32_t>(files.size());
    if (n_samples == 0) {
        std::cerr << "No sample files listed\n";
        return 1;
    }

    // Pass 1: parse sample 0 metadata & record prefix hash (rsid\tchrom\tpos)
    std::vector<uint64_t> ref_hashes;
    ref_hashes.reserve(1600000);
    {
        std::string p0 = samples_dir + "/" + files[0];
        FILE* fp = std::fopen(p0.c_str(), "rb");
        if (!fp) { std::perror(p0.c_str()); return 1; }
        std::fseek(fp, 0, SEEK_END);
        long fsize = std::ftell(fp);
        std::fseek(fp, 0, SEEK_SET);
        std::string buf(fsize, '\0');
        if (std::fread(buf.data(), 1, fsize, fp) != static_cast<size_t>(fsize)) {
            std::cerr << "Failed to read sample 0\n";
            return 1;
        }
        std::fclose(fp);

        FILE* tsv = std::fopen(out_tsv.c_str(), "wb");
        if (!tsv) { std::perror(out_tsv.c_str()); return 1; }
        static char tsv_buf[1 << 20];
        std::setvbuf(tsv, tsv_buf, _IOFBF, sizeof(tsv_buf));

        const char* cur = buf.data();
        const char* end = cur + buf.size();
        uint32_t idx = 0;
        while (cur < end) {
            const char* nl = static_cast<const char*>(std::memchr(cur, '\n', end - cur));
            const char* lend = nl ? nl : end;
            const char* clean_end = (lend > cur && *(lend - 1) == '\r') ? (lend - 1) : lend;
            if (clean_end > cur && *cur != '#') {
                const char* last_tab = nullptr;
                for (const char* q = clean_end - 1; q >= cur; --q) {
                    if (*q == '\t') { last_tab = q; break; }
                }
                if (!last_tab) {
                    std::cerr << "Malformed line in sample 0 at idx " << idx << "\n";
                    return 1;
                }
                size_t prefix_len = static_cast<size_t>(last_tab - cur);
                ref_hashes.push_back(fnv1a_prefix(cur, prefix_len));
                std::fprintf(tsv, "%u\t", idx);
                std::fwrite(cur, 1, prefix_len, tsv);
                std::fputc('\n', tsv);
                ++idx;
            }
            cur = nl ? (nl + 1) : end;
        }
        std::fclose(tsv);
    }

    const uint32_t n_snps = static_cast<uint32_t>(ref_hashes.size());
    const size_t row_bytes = (n_samples + 1) / 2;
    std::cout << "Parsed reference SNP manifest: " << n_snps << " SNPs, " << n_samples
              << " samples, matrix bytes=" << (static_cast<uint64_t>(n_snps) * row_bytes) << "\n" << std::flush;

    std::vector<uint8_t> matrix(static_cast<size_t>(n_snps) * row_bytes, 0);

    std::atomic<uint32_t> next_pair{0};
    const uint32_t n_pairs = static_cast<uint32_t>(row_bytes);
    std::atomic<uint32_t> done_samples{0};
    std::atomic<bool> failed{false};
    std::mutex err_mtx;
    uint64_t global_counts[15] = {0};
    std::unordered_map<std::string, uint64_t> unknown_gts;

    auto read_sample = [&](uint32_t s_idx, std::vector<uint8_t>& col, uint64_t local_counts[15],
                           std::unordered_map<std::string, uint64_t>& local_unk, std::string& io_buf) -> bool {
        std::string path = samples_dir + "/" + files[s_idx];
        FILE* fp = std::fopen(path.c_str(), "rb");
        if (!fp) {
            std::lock_guard<std::mutex> lk(err_mtx);
            std::cerr << "Cannot open " << path << "\n";
            return false;
        }
        std::fseek(fp, 0, SEEK_END);
        long fsize = std::ftell(fp);
        std::fseek(fp, 0, SEEK_SET);
        io_buf.resize(static_cast<size_t>(fsize));
        if (std::fread(io_buf.data(), 1, static_cast<size_t>(fsize), fp) != static_cast<size_t>(fsize)) {
            std::fclose(fp);
            std::lock_guard<std::mutex> lk(err_mtx);
            std::cerr << "Short read on " << path << "\n";
            return false;
        }
        std::fclose(fp);

        const char* cur = io_buf.data();
        const char* end = cur + io_buf.size();
        uint32_t idx = 0;
        while (cur < end) {
            const char* nl = static_cast<const char*>(std::memchr(cur, '\n', end - cur));
            const char* lend = nl ? nl : end;
            const char* clean_end = (lend > cur && *(lend - 1) == '\r') ? (lend - 1) : lend;
            if (clean_end > cur && *cur != '#') {
                if (idx >= n_snps) {
                    std::lock_guard<std::mutex> lk(err_mtx);
                    std::cerr << "Extra SNP row in " << files[s_idx] << "\n";
                    return false;
                }
                const char* last_tab = nullptr;
                for (const char* q = clean_end - 1; q >= cur; --q) {
                    if (*q == '\t') { last_tab = q; break; }
                }
                if (!last_tab) {
                    std::lock_guard<std::mutex> lk(err_mtx);
                    std::cerr << "Malformed row " << idx << " in " << files[s_idx] << "\n";
                    return false;
                }
                size_t prefix_len = static_cast<size_t>(last_tab - cur);
                if (fnv1a_prefix(cur, prefix_len) != ref_hashes[idx]) {
                    std::lock_guard<std::mutex> lk(err_mtx);
                    std::cerr << "SNP mismatch at row " << idx << " in " << files[s_idx] << "\n";
                    return false;
                }
                const char* gt = last_tab + 1;
                size_t gt_len = static_cast<size_t>(clean_end - gt);
                uint8_t code = encode_gt(gt, gt_len);
                col[idx] = code;
                local_counts[code]++;
                if (code == 14) {
                    local_unk[std::string(gt, gt_len)]++;
                }
                ++idx;
            }
            cur = nl ? (nl + 1) : end;
        }
        if (idx != n_snps) {
            std::lock_guard<std::mutex> lk(err_mtx);
            std::cerr << "Row count mismatch in " << files[s_idx] << ": got " << idx << " expected " << n_snps << "\n";
            return false;
        }
        return true;
    };

    std::vector<std::thread> workers;
    workers.reserve(n_threads);
    for (int t = 0; t < n_threads; ++t) {
        workers.emplace_back([&]() {
            std::vector<uint8_t> col_lo(n_snps), col_hi(n_snps);
            std::string io_buf;
            io_buf.reserve(40 << 20);
            uint64_t local_counts[15] = {0};
            std::unordered_map<std::string, uint64_t> local_unk;

            while (!failed.load(std::memory_order_relaxed)) {
                uint32_t pair_idx = next_pair.fetch_add(1, std::memory_order_relaxed);
                if (pair_idx >= n_pairs) break;
                uint32_t s_lo = pair_idx * 2;
                uint32_t s_hi = s_lo + 1;

                if (!read_sample(s_lo, col_lo, local_counts, local_unk, io_buf)) {
                    failed.store(true);
                    return;
                }
                done_samples.fetch_add(1, std::memory_order_relaxed);

                if (s_hi < n_samples) {
                    if (!read_sample(s_hi, col_hi, local_counts, local_unk, io_buf)) {
                        failed.store(true);
                        return;
                    }
                    done_samples.fetch_add(1, std::memory_order_relaxed);
                    for (uint32_t i = 0; i < n_snps; ++i) {
                        matrix[static_cast<size_t>(i) * row_bytes + pair_idx] =
                            static_cast<uint8_t>((col_lo[i] & 0x0F) | ((col_hi[i] & 0x0F) << 4));
                    }
                } else {
                    for (uint32_t i = 0; i < n_snps; ++i) {
                        matrix[static_cast<size_t>(i) * row_bytes + pair_idx] =
                            static_cast<uint8_t>(col_lo[i] & 0x0F);
                    }
                }
            }
            std::lock_guard<std::mutex> lk(err_mtx);
            for (int c = 0; c < 15; ++c) global_counts[c] += local_counts[c];
            for (auto& kv : local_unk) unknown_gts[kv.first] += kv.second;
        });
    }

    for (auto& w : workers) w.join();
    if (failed.load()) return 2;

    static const char* names[15] = {
        "--", "AA", "CC", "GG", "TT", "AC", "AG", "AT", "CG", "CT", "GT", "II", "DD", "DI", "UNK"
    };
    std::cout << "Genotype call totals across " << done_samples.load() << " samples:\n";
    for (int c = 0; c < 15; ++c) {
        if (global_counts[c] > 0) {
            std::cout << "  [" << c << "] " << names[c] << ": " << global_counts[c] << "\n";
        }
    }
    if (!unknown_gts.empty()) {
        std::cout << "WARNING unknown genotypes:\n";
        for (auto& kv : unknown_gts) {
            std::cout << "  '" << kv.first << "': " << kv.second << "\n";
        }
    }

    FILE* out = std::fopen(out_bin.c_str(), "wb");
    if (!out) { std::perror(out_bin.c_str()); return 1; }
    const char magic[8] = {'K','A','R','S','2','0','2','1'};
    std::fwrite(magic, 1, 8, out);
    std::fwrite(&n_snps, sizeof(uint32_t), 1, out);
    std::fwrite(&n_samples, sizeof(uint32_t), 1, out);
    const size_t total = matrix.size();
    const size_t chunk = 64 << 20;
    for (size_t off = 0; off < total; off += chunk) {
        size_t n = std::min(chunk, total - off);
        if (std::fwrite(matrix.data() + off, 1, n, out) != n) {
            std::cerr << "Failed writing output binary\n";
            std::fclose(out);
            return 1;
        }
    }
    std::fclose(out);
    std::cout << "Wrote " << out_bin << " (" << (16 + total) << " bytes)\n";
    return 0;
}
