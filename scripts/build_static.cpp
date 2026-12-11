#include <algorithm>
#include <atomic>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <sqlite3.h>
#include <string>
#include <thread>
#include <vector>
#include <zlib.h>

struct SnpRow {
    uint32_t idx;
    uint8_t chrom;
    uint32_t pos;
    std::string rsid;
    std::string rsid_l;
};

static std::vector<uint8_t> deflate_raw(const uint8_t* src, size_t len, int level = 9) {
    z_stream zs{};
    if (deflateInit2(&zs, level, Z_DEFLATED, -15, 9, Z_DEFAULT_STRATEGY) != Z_OK) {
        std::cerr << "deflateInit2 failed\n";
        std::exit(1);
    }
    uLong bound = deflateBound(&zs, static_cast<uLong>(len));
    std::vector<uint8_t> out(bound);
    zs.next_in = const_cast<Bytef*>(src);
    zs.avail_in = static_cast<uInt>(len);
    zs.next_out = out.data();
    zs.avail_out = static_cast<uInt>(bound);
    int rc = deflate(&zs, Z_FINISH);
    if (rc != Z_STREAM_END) {
        std::cerr << "deflate failed rc=" << rc << "\n";
        std::exit(1);
    }
    out.resize(zs.total_out);
    deflateEnd(&zs);
    return out;
}

static std::string json_escape(const std::string& s) {
    std::string out;
    out.reserve(s.size() + 2);
    out.push_back('"');
    for (char c : s) {
        if (c == '"' || c == '\\') out.push_back('\\');
        out.push_back(c);
    }
    out.push_back('"');
    return out;
}

int main(int argc, char** argv) {
    if (argc < 4) {
        std::cerr << "Usage: build_static <genotypes.bin> <snp_index.sqlite> <out_data_dir> [threads]\n";
        return 1;
    }
    std::string bin_path = argv[1];
    std::string db_path = argv[2];
    std::string out_dir = argv[3];
    int n_threads = (argc >= 5) ? std::max(1, std::atoi(argv[4])) : 20;

    // 1. Read genotypes.bin
    FILE* bf = std::fopen(bin_path.c_str(), "rb");
    if (!bf) { std::perror(bin_path.c_str()); return 1; }
    char magic[8];
    uint32_t n_snps = 0, n_samples = 0;
    if (std::fread(magic, 1, 8, bf) != 8 || std::memcmp(magic, "KARS2021", 8) != 0 ||
        std::fread(&n_snps, 4, 1, bf) != 1 || std::fread(&n_samples, 4, 1, bf) != 1) {
        std::cerr << "Bad genotypes.bin header\n";
        return 1;
    }
    const size_t rb4 = (n_samples + 1) / 2;
    const size_t rb2 = (n_samples + 3) / 4;
    const size_t mat_bytes = static_cast<size_t>(n_snps) * rb4;
    std::vector<uint8_t> mat(mat_bytes);
    if (std::fread(mat.data(), 1, mat_bytes, bf) != mat_bytes) {
        std::cerr << "Short read on genotypes.bin\n";
        return 1;
    }
    std::fclose(bf);
    std::cout << "Loaded genotypes.bin: " << n_snps << " SNPs x " << n_samples << " samples\n" << std::flush;

    // 2. Pack genotype blocks (128 SNPs per block, raw-deflate level 9)
    const uint32_t GT_BLOCK = 128;
    const uint32_t n_gt_blocks = (n_snps + GT_BLOCK - 1) / GT_BLOCK;
    std::vector<std::vector<uint8_t>> gt_comp(n_gt_blocks);
    std::atomic<uint32_t> next_blk{0};
    std::atomic<uint64_t> cnt_bi{0}, cnt_mono{0}, cnt_raw4{0};

    std::vector<std::thread> workers;
    workers.reserve(n_threads);
    for (int t = 0; t < n_threads; ++t) {
        workers.emplace_back([&]() {
            std::vector<uint8_t> raw;
            raw.reserve(GT_BLOCK * (1 + rb4));
            std::vector<uint8_t> codes(n_samples);
            uint64_t l_bi = 0, l_mono = 0, l_raw4 = 0;
            while (true) {
                uint32_t b = next_blk.fetch_add(1, std::memory_order_relaxed);
                if (b >= n_gt_blocks) break;
                uint32_t s0 = b * GT_BLOCK;
                uint32_t s1 = std::min(n_snps, s0 + GT_BLOCK);
                raw.clear();
                for (uint32_t r = s0; r < s1; ++r) {
                    const uint8_t* row = mat.data() + static_cast<size_t>(r) * rb4;
                    uint8_t seen = 0;
                    bool non_acgt = false;
                    uint32_t miss = 0;
                    uint32_t hom_cnt[4] = {0, 0, 0, 0};
                    for (uint32_t s = 0; s < n_samples; ++s) {
                        uint8_t byte = row[s >> 1];
                        uint8_t c = (s & 1) ? (byte >> 4) : (byte & 0x0F);
                        codes[s] = c;
                        switch (c) {
                            case 0: miss++; break;
                            case 1: seen |= 1; hom_cnt[0]++; break;
                            case 2: seen |= 2; hom_cnt[1]++; break;
                            case 3: seen |= 4; hom_cnt[2]++; break;
                            case 4: seen |= 8; hom_cnt[3]++; break;
                            case 5: seen |= 3; break;
                            case 6: seen |= 5; break;
                            case 7: seen |= 9; break;
                            case 8: seen |= 6; break;
                            case 9: seen |= 10; break;
                            case 10: seen |= 12; break;
                            default: non_acgt = true; break;
                        }
                    }
                    int al[4];
                    int nal = 0;
                    for (int k = 0; k < 4; ++k) if ((seen >> k) & 1) al[nal++] = k;

                    if (!non_acgt && nal == 1 && miss == 0) {
                        uint8_t hdr = static_cast<uint8_t>((1 << 4) | (al[0] << 2) | al[0]);
                        raw.push_back(hdr);
                        l_mono++;
                    } else if (!non_acgt && (nal == 2 || nal == 1)) {
                        int a0 = al[0];
                        int a1 = (nal == 2) ? al[1] : al[0];
                        if (nal == 2 && hom_cnt[a1] > hom_cnt[a0]) std::swap(a0, a1);
                        uint8_t hdr = static_cast<uint8_t>((0 << 4) | (a1 << 2) | a0);
                        raw.push_back(hdr);
                        uint8_t lut[15];
                        std::memset(lut, 1, sizeof(lut));
                        lut[0] = 3;
                        lut[a0 + 1] = 0;
                        if (nal == 2) lut[a1 + 1] = 2;
                        for (uint32_t s = 0; s < n_samples; s += 4) {
                            uint8_t v = lut[codes[s]];
                            if (s + 1 < n_samples) v |= static_cast<uint8_t>(lut[codes[s + 1]] << 2);
                            if (s + 2 < n_samples) v |= static_cast<uint8_t>(lut[codes[s + 2]] << 4);
                            if (s + 3 < n_samples) v |= static_cast<uint8_t>(lut[codes[s + 3]] << 6);
                            raw.push_back(v);
                        }
                        l_bi++;
                    } else {
                        raw.push_back(static_cast<uint8_t>(2 << 4));
                        raw.insert(raw.end(), row, row + rb4);
                        l_raw4++;
                    }
                }
                gt_comp[b] = deflate_raw(raw.data(), raw.size(), 9);
            }
            cnt_bi += l_bi;
            cnt_mono += l_mono;
            cnt_raw4 += l_raw4;
        });
    }
    for (auto& w : workers) w.join();
    // Free 587 MB matrix immediately
    std::vector<uint8_t>().swap(mat);

    std::cout << "Genotype blocks compressed: biallelic=" << cnt_bi.load()
              << ", monomorphic=" << cnt_mono.load()
              << ", fallback_4bit=" << cnt_raw4.load() << "\n" << std::flush;

    // Write genotype shards (<= 22 MB each so well under GitHub's 50 MB warning / 100 MB cap)
    const uint32_t MAX_SHARD = 22000000;
    uint32_t shard_id = 0;
    uint32_t shard_off = 0;
    FILE* sf = nullptr;
    auto open_shard = [&](uint32_t sid) {
        if (sf) std::fclose(sf);
        std::string sp = out_dir + "/gt_" + std::to_string(sid) + ".bin";
        sf = std::fopen(sp.c_str(), "wb");
        if (!sf) { std::perror(sp.c_str()); std::exit(1); }
    };
    open_shard(0);

    std::vector<uint32_t> dir_entries(n_gt_blocks * 2);
    uint64_t total_gt_bytes = 0;
    for (uint32_t b = 0; b < n_gt_blocks; ++b) {
        uint32_t clen = static_cast<uint32_t>(gt_comp[b].size());
        if (shard_off > 0 && shard_off + clen > MAX_SHARD) {
            shard_id++;
            shard_off = 0;
            open_shard(shard_id);
        }
        if (shard_id >= 64 || clen >= (1u << 26)) {
            std::cerr << "Shard/block overflow\n";
            return 1;
        }
        std::fwrite(gt_comp[b].data(), 1, clen, sf);
        dir_entries[b * 2] = shard_off;
        dir_entries[b * 2 + 1] = (shard_id << 26) | clen;
        shard_off += clen;
        total_gt_bytes += clen;
    }
    if (sf) std::fclose(sf);
    std::vector<std::vector<uint8_t>>().swap(gt_comp);

    {
        FILE* df = std::fopen((out_dir + "/gt_dir.bin").c_str(), "wb");
        uint32_t hdr[4] = {n_snps, n_samples, GT_BLOCK, n_gt_blocks};
        std::fwrite(hdr, 4, 4, df);
        std::fwrite(dir_entries.data(), 4, dir_entries.size(), df);
        std::fclose(df);
    }
    std::cout << "Wrote " << (shard_id + 1) << " genotype shards, total " << total_gt_bytes
              << " bytes (" << (total_gt_bytes / 1e6) << " MB), gt_dir.bin=" << (16 + dir_entries.size() * 4) << " bytes\n" << std::flush;

    // 3. Load SNP metadata from SQLite
    sqlite3* db = nullptr;
    if (sqlite3_open_v2(db_path.c_str(), &db, SQLITE_OPEN_READONLY, nullptr) != SQLITE_OK) {
        std::cerr << "Cannot open sqlite db\n";
        return 1;
    }
    std::vector<SnpRow> snps;
    snps.reserve(n_snps);
    sqlite3_stmt* stmt = nullptr;
    sqlite3_prepare_v2(db, "SELECT idx, rsid, rsid_l, chrom, pos FROM snps ORDER BY idx", -1, &stmt, nullptr);
    while (sqlite3_step(stmt) == SQLITE_ROW) {
        SnpRow r;
        r.idx = static_cast<uint32_t>(sqlite3_column_int(stmt, 0));
        r.rsid = reinterpret_cast<const char*>(sqlite3_column_text(stmt, 1));
        r.rsid_l = reinterpret_cast<const char*>(sqlite3_column_text(stmt, 2));
        r.chrom = static_cast<uint8_t>(sqlite3_column_int(stmt, 3));
        r.pos = static_cast<uint32_t>(sqlite3_column_int(stmt, 4));
        snps.push_back(std::move(r));
    }
    sqlite3_finalize(stmt);
    sqlite3_close(db);
    std::cout << "Loaded " << snps.size() << " SNP rows from SQLite\n" << std::flush;

    // 4. Build coordinate-sorted pos_idx.bin (1024 SNPs per block, delta-encoded pos)
    {
        std::vector<uint32_t> order(n_snps);
        for (uint32_t i = 0; i < n_snps; ++i) order[i] = i;
        std::sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) {
            if (snps[a].chrom != snps[b].chrom) return snps[a].chrom < snps[b].chrom;
            if (snps[a].pos != snps[b].pos) return snps[a].pos < snps[b].pos;
            return snps[a].idx < snps[b].idx;
        });
        const uint32_t POS_BLOCK = 1024;
        const uint32_t n_pb = (n_snps + POS_BLOCK - 1) / POS_BLOCK;
        std::vector<std::vector<uint8_t>> pcomp(n_pb);
        std::atomic<uint32_t> pnext{0};
        workers.clear();
        for (int t = 0; t < n_threads; ++t) {
            workers.emplace_back([&]() {
                std::string txt;
                txt.reserve(32768);
                char line[128];
                while (true) {
                    uint32_t b = pnext.fetch_add(1, std::memory_order_relaxed);
                    if (b >= n_pb) break;
                    uint32_t s0 = b * POS_BLOCK;
                    uint32_t s1 = std::min(n_snps, s0 + POS_BLOCK);
                    txt.clear();
                    uint8_t prev_c = 0;
                    uint32_t prev_p = 0;
                    for (uint32_t i = s0; i < s1; ++i) {
                        const auto& r = snps[order[i]];
                        uint32_t dp = (r.chrom == prev_c) ? (r.pos - prev_p) : r.pos;
                        int n = std::snprintf(line, sizeof(line), "%u\t%u\t%s\t%u\n", r.chrom, dp, r.rsid.c_str(), r.idx);
                        txt.append(line, n);
                        prev_c = r.chrom;
                        prev_p = r.pos;
                    }
                    pcomp[b] = deflate_raw(reinterpret_cast<const uint8_t*>(txt.data()), txt.size(), 9);
                }
            });
        }
        for (auto& w : workers) w.join();

        FILE* pf = std::fopen((out_dir + "/pos_idx.bin").c_str(), "wb");
        std::vector<uint32_t> offs;
        offs.reserve(n_pb + 1);
        uint32_t off = 0;
        for (uint32_t b = 0; b < n_pb; ++b) {
            offs.push_back(off);
            std::fwrite(pcomp[b].data(), 1, pcomp[b].size(), pf);
            off += static_cast<uint32_t>(pcomp[b].size());
        }
        offs.push_back(off);
        std::fclose(pf);

        std::ofstream dj(out_dir + "/pos_dir.json");
        dj << "{\"block\":" << POS_BLOCK << ",\"first\":[";
        for (uint32_t b = 0; b < n_pb; ++b) {
            const auto& r = snps[order[b * POS_BLOCK]];
            if (b) dj << ',';
            dj << '[' << static_cast<int>(r.chrom) << ',' << r.pos << ']';
        }
        dj << "],\"offs\":[";
        for (size_t i = 0; i < offs.size(); ++i) {
            if (i) dj << ',';
            dj << offs[i];
        }
        dj << "]}";
        dj.close();
        std::cout << "Wrote pos_idx.bin: " << off << " bytes (" << (off / 1e6) << " MB), blocks=" << n_pb << "\n" << std::flush;
    }

    // 5. Build lexicographically sorted rs_idx.bin (512 SNPs per block)
    {
        std::vector<uint32_t> order(n_snps);
        for (uint32_t i = 0; i < n_snps; ++i) order[i] = i;
        std::sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) {
            if (snps[a].rsid_l != snps[b].rsid_l) return snps[a].rsid_l < snps[b].rsid_l;
            return snps[a].idx < snps[b].idx;
        });
        const uint32_t RS_BLOCK = 512;
        const uint32_t n_rb = (n_snps + RS_BLOCK - 1) / RS_BLOCK;
        std::vector<std::vector<uint8_t>> rcomp(n_rb);
        std::atomic<uint32_t> rnext{0};
        workers.clear();
        for (int t = 0; t < n_threads; ++t) {
            workers.emplace_back([&]() {
                std::string txt;
                txt.reserve(24576);
                char line[128];
                while (true) {
                    uint32_t b = rnext.fetch_add(1, std::memory_order_relaxed);
                    if (b >= n_rb) break;
                    uint32_t s0 = b * RS_BLOCK;
                    uint32_t s1 = std::min(n_snps, s0 + RS_BLOCK);
                    txt.clear();
                    for (uint32_t i = s0; i < s1; ++i) {
                        const auto& r = snps[order[i]];
                        int n = std::snprintf(line, sizeof(line), "%s\t%u\t%u\t%u\n", r.rsid.c_str(), r.chrom, r.pos, r.idx);
                        txt.append(line, n);
                    }
                    rcomp[b] = deflate_raw(reinterpret_cast<const uint8_t*>(txt.data()), txt.size(), 9);
                }
            });
        }
        for (auto& w : workers) w.join();

        FILE* rf = std::fopen((out_dir + "/rs_idx.bin").c_str(), "wb");
        std::vector<uint32_t> offs;
        offs.reserve(n_rb + 1);
        uint32_t off = 0;
        for (uint32_t b = 0; b < n_rb; ++b) {
            offs.push_back(off);
            std::fwrite(rcomp[b].data(), 1, rcomp[b].size(), rf);
            off += static_cast<uint32_t>(rcomp[b].size());
        }
        offs.push_back(off);
        std::fclose(rf);

        std::ofstream dj(out_dir + "/rs_dir.json");
        dj << "{\"block\":" << RS_BLOCK << ",\"keys\":[";
        for (uint32_t b = 0; b < n_rb; ++b) {
            if (b) dj << ',';
            dj << json_escape(snps[order[b * RS_BLOCK]].rsid_l);
        }
        dj << "],\"offs\":[";
        for (size_t i = 0; i < offs.size(); ++i) {
            if (i) dj << ',';
            dj << offs[i];
        }
        dj << "]}";
        dj.close();
        std::cout << "Wrote rs_idx.bin: " << off << " bytes (" << (off / 1e6) << " MB), blocks=" << n_rb << "\n" << std::flush;
    }

    return 0;
}
