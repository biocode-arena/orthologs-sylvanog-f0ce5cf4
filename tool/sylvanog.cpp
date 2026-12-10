#include <algorithm>
#include <array>
#include <atomic>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <iterator>
#include <limits>
#include <mutex>
#include <stdexcept>
#include <string>
#include <string_view>
#include <thread>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace {

struct Protein {
    std::string id;
    std::string seq;
    uint32_t genome{};
    std::vector<uint32_t> words;
    std::vector<uint32_t> reduced_words;
    std::vector<std::pair<uint32_t, uint32_t>> seeds3;
    int self_score{};
};

uint64_t octal_field(const char* p, size_t n) {
    uint64_t x = 0;
    size_t i = 0;
    while (i < n && (p[i] == ' ' || p[i] == '\0')) ++i;
    for (; i < n && p[i] >= '0' && p[i] <= '7'; ++i) x = x * 8 + (p[i] - '0');
    return x;
}

std::string tar_name(const char* h) {
    size_t n = 0;
    while (n < 100 && h[n] != '\0') ++n;
    return std::string(h, n);
}

void parse_fasta(const std::string& data, uint32_t genome, std::vector<Protein>& proteins,
                 std::unordered_set<std::string>& seen) {
    std::string id, seq;
    auto emit = [&]() {
        if (id.empty()) return;
        if (!seen.insert(id).second) throw std::runtime_error("duplicate protein ID: " + id);
        if (seq.empty()) throw std::runtime_error("empty protein sequence: " + id);
        proteins.push_back({std::move(id), std::move(seq), genome, {}, {}, {}, 0});
        id.clear(); seq.clear();
    };
    size_t pos = 0;
    while (pos <= data.size()) {
        size_t end = data.find('\n', pos);
        if (end == std::string::npos) end = data.size();
        std::string_view line(data.data() + pos, end - pos);
        if (!line.empty() && line.back() == '\r') line.remove_suffix(1);
        if (!line.empty() && line.front() == '>') {
            emit();
            size_t b = 1, e = b;
            while (e < line.size() && !std::isspace(static_cast<unsigned char>(line[e]))) ++e;
            if (e == b) throw std::runtime_error("empty FASTA identifier");
            id.assign(line.substr(b, e - b));
            for (char c : id) if (std::isspace(static_cast<unsigned char>(c)))
                throw std::runtime_error("whitespace in FASTA identifier");
        } else if (!line.empty()) {
            if (id.empty()) throw std::runtime_error("sequence before FASTA header");
            for (char c : line) {
                if (!std::isspace(static_cast<unsigned char>(c)))
                    seq.push_back(static_cast<char>(std::toupper(static_cast<unsigned char>(c))));
            }
        }
        if (end == data.size()) break;
        pos = end + 1;
    }
    emit();
}

std::vector<Protein> read_tar(const std::string& path, uint32_t& genomes) {
    std::ifstream in(path, std::ios::binary);
    if (!in) throw std::runtime_error("cannot open input archive: " + path);
    std::vector<Protein> proteins;
    std::unordered_set<std::string> ids;
    std::array<char, 512> h{};
    genomes = 0;
    while (in.read(h.data(), h.size())) {
        bool zero = true;
        for (char c : h) if (c) { zero = false; break; }
        if (zero) break;
        std::string name = tar_name(h.data());
        uint64_t size = octal_field(h.data() + 124, 12);
        char type = h[156];
        if ((type != '\0' && type != '0') || name.find('/') != std::string::npos ||
            name.size() < 5 || name.substr(name.size() - 4) != ".faa")
            throw std::runtime_error("archive is not a flat regular-file .faa tar");
        if (size > static_cast<uint64_t>(std::numeric_limits<size_t>::max()))
            throw std::runtime_error("FASTA member too large");
        std::string data(static_cast<size_t>(size), '\0');
        if (!in.read(data.data(), static_cast<std::streamsize>(size)))
            throw std::runtime_error("truncated archive member: " + name);
        const uint64_t padding = (512 - size % 512) % 512;
        if (padding) in.ignore(static_cast<std::streamsize>(padding));
        size_t before = proteins.size();
        parse_fasta(data, genomes, proteins, ids);
        if (proteins.size() == before) throw std::runtime_error("empty FASTA member: " + name);
        ++genomes;
    }
    if (genomes == 0 || proteins.empty()) throw std::runtime_error("archive contains no proteomes");
    return proteins;
}

int aa_code(char c) {
    static const std::array<int8_t, 256> table = [] {
        std::array<int8_t, 256> a{};
        a.fill(-1);
        std::string s = "ACDEFGHIKLMNPQRSTVWY";
        for (int i = 0; i < 20; ++i) a[static_cast<unsigned char>(s[i])] = static_cast<int8_t>(i);
        return a;
    }();
    return table[static_cast<unsigned char>(c)];
}

int reduced_code(char c) {
    switch (c) {
        case 'A': case 'G': return 0;
        case 'D': case 'E': return 1;
        case 'N': case 'Q': return 2;
        case 'K': case 'R': return 3;
        case 'I': case 'L': case 'M': case 'V': return 4;
        case 'F': case 'Y': case 'W': return 5;
        case 'S': case 'T': return 6;
        case 'C': return 7;
        case 'H': return 8;
        case 'P': return 9;
        default: return -1;
    }
}

int sub_score(char a, char b) {
    // BLOSUM62, in the conventional ARNDCQEGHILKMFPSTWYV order.
    static constexpr int8_t m[20][20] = {
        { 4,-1,-2,-2, 0,-1,-1, 0,-2,-1,-1,-1,-1,-2,-1, 1, 0,-3,-2, 0},
        {-1, 5, 0,-2,-3, 1, 0,-2, 0,-3,-2, 2,-1,-3,-2,-1,-1,-3,-2,-3},
        {-2, 0, 6, 1,-3, 0, 0, 0, 1,-3,-3, 0,-2,-3,-2, 1, 0,-4,-2,-3},
        {-2,-2, 1, 6,-3, 0, 2,-1,-1,-3,-4,-1,-3,-3,-1, 0,-1,-4,-3,-3},
        { 0,-3,-3,-3, 9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1},
        {-1, 1, 0, 0,-3, 5, 2,-2, 0,-3,-2, 1, 0,-3,-1, 0,-1,-2,-1,-2},
        {-1, 0, 0, 2,-4, 2, 5,-2, 0,-3,-3, 1,-2,-3,-1, 0,-1,-3,-2,-2},
        { 0,-2, 0,-1,-3,-2,-2, 6,-2,-4,-4,-2,-3,-3,-2, 0,-2,-2,-3,-3},
        {-2, 0, 1,-1,-3, 0, 0,-2, 8,-3,-3,-1,-2,-1,-2,-1,-2,-2, 2,-3},
        {-1,-3,-3,-3,-1,-3,-3,-4,-3, 4, 2,-3, 1, 0,-3,-2,-1,-3,-1, 3},
        {-1,-2,-3,-4,-1,-2,-3,-4,-3, 2, 4,-2, 2, 0,-3,-2,-1,-2,-1, 1},
        {-1, 2, 0,-1,-3, 1, 1,-2,-1,-3,-2, 5,-1,-3,-1, 0,-1,-3,-2,-2},
        {-1,-1,-2,-3,-1, 0,-2,-3,-2, 1, 2,-1, 5, 0,-2,-1,-1,-1,-1, 1},
        {-2,-3,-3,-3,-2,-3,-3,-3,-1, 0, 0,-3, 0, 6,-4,-2,-2, 1, 3,-1},
        {-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4, 7,-1,-1,-4,-3,-2},
        { 1,-1, 1, 0,-1, 0, 0, 0,-1,-2,-2, 0,-1,-2,-1, 4, 1,-3,-2,-2},
        { 0,-1, 0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1, 1, 5,-2,-2, 0},
        {-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1, 1,-4,-3,-2,11, 2,-3},
        {-2,-2,-2,-3,-2,-1,-2,-3, 2,-1,-1,-2,-1, 3,-3,-2,-2, 2, 7,-1},
        { 0,-3,-3,-3,-1,-2,-2,-3,-3, 3, 1,-2, 1,-1,-2,-2, 0,-3,-1, 4}
    };
    static const std::array<int8_t, 256> idx = [] {
        std::array<int8_t, 256> x{}; x.fill(-1);
        std::string order = "ARNDCQEGHILKMFPSTWYV";
        for (int i = 0; i < 20; ++i) x[static_cast<unsigned char>(order[i])] = static_cast<int8_t>(i);
        return x;
    }();
    int x = idx[static_cast<unsigned char>(a)], y = idx[static_cast<unsigned char>(b)];
    return (x < 0 || y < 0) ? -4 : m[x][y];
}

void make_words(Protein& p) {
    constexpr int K = 4;
    uint32_t word = 0;
    int run = 0;
    for (char c : p.seq) {
        int x = aa_code(c);
        if (x < 0) { word = 0; run = 0; continue; }
        word = (word * 20u + static_cast<uint32_t>(x)) % 160000u;
        if (++run >= K) p.words.push_back(word);
    }
    std::sort(p.words.begin(), p.words.end());
    p.words.erase(std::unique(p.words.begin(), p.words.end()), p.words.end());
    uint32_t reduced = 0;
    run = 0;
    for (char c : p.seq) {
        int x = reduced_code(c);
        if (x < 0) { reduced = 0; run = 0; continue; }
        reduced = (reduced * 10u + static_cast<uint32_t>(x)) % 1000000u;
        if (++run >= 6) p.reduced_words.push_back(160000u + reduced);
    }
    std::sort(p.reduced_words.begin(), p.reduced_words.end());
    p.reduced_words.erase(std::unique(p.reduced_words.begin(), p.reduced_words.end()), p.reduced_words.end());
    uint32_t seed = 0;
    run = 0;
    for (uint32_t pos = 0; pos < p.seq.size(); ++pos) {
        int x = aa_code(p.seq[pos]);
        if (x < 0) { seed = 0; run = 0; continue; }
        seed = (seed * 20u + static_cast<uint32_t>(x)) % 8000u;
        if (++run >= 3) p.seeds3.emplace_back(seed, pos - 2);
    }
    std::sort(p.seeds3.begin(), p.seeds3.end());
    p.self_score = 0;
    for (char c : p.seq) p.self_score += std::max(1, sub_score(c, c));
}

struct Edge { uint32_t a, b; float score; };

int floor_div8(int x) { return x >= 0 ? x / 8 : -((-x + 7) / 8); }

std::array<int, 3> seed_diagonals(const Protein& a, const Protein& b) {
    static thread_local std::unordered_map<int, int> hist;
    hist.clear();
    if (hist.bucket_count() < 256) hist.reserve(256);
    size_t i = 0, j = 0;
    while (i < a.seeds3.size() && j < b.seeds3.size()) {
        uint32_t ca = a.seeds3[i].first, cb = b.seeds3[j].first;
        if (ca < cb) { ++i; continue; }
        if (cb < ca) { ++j; continue; }
        size_t ie = i + 1, je = j + 1;
        while (ie < a.seeds3.size() && a.seeds3[ie].first == ca) ++ie;
        while (je < b.seeds3.size() && b.seeds3[je].first == cb) ++je;
        if ((ie - i) * (je - j) <= 64) {
            for (size_t x = i; x < ie; ++x) for (size_t y = j; y < je; ++y) {
                int d = static_cast<int>(b.seeds3[y].second) - static_cast<int>(a.seeds3[x].second);
                ++hist[floor_div8(d)];
            }
        }
        i = ie; j = je;
    }
    std::array<std::pair<int,int>, 3> top{{{-1,0},{-1,0},{-1,0}}};
    for (auto [bin, count] : hist) {
        for (int k = 0; k < 3; ++k) if (count > top[k].first) {
            for (int z = 2; z > k; --z) top[z] = top[z-1];
            top[k] = {count, bin * 8 + 3}; break;
        }
    }
    if (top[0].first < 0) top[0] = {0, (static_cast<int>(b.seq.size()) - static_cast<int>(a.seq.size())) / 2};
    return {top[0].second, top[1].first < 0 ? top[0].second : top[1].second,
            top[2].first < 0 ? top[0].second : top[2].second};
}

int banded_local(const Protein& a, const Protein& b, int diagonal, int half_width,
                 std::vector<int>& prev, std::vector<int>& cur) {
    const int n = static_cast<int>(a.seq.size()), m = static_cast<int>(b.seq.size());
    if (prev.size() < static_cast<size_t>(m + 1)) prev.resize(static_cast<size_t>(m + 1));
    if (cur.size() < static_cast<size_t>(m + 1)) cur.resize(static_cast<size_t>(m + 1));
    int best = 0, prev_l = 1, prev_r = 0;
    for (int i = 1; i <= n; ++i) {
        int l = std::max(1, i + diagonal - half_width);
        int r = std::min(m, i + diagonal + half_width);
        if (l > r) { prev_l = 1; prev_r = 0; std::swap(prev, cur); continue; }
        cur[l - 1] = 0;
        for (int j = l; j <= r; ++j) {
            int diag = (j - 1 >= prev_l && j - 1 <= prev_r) ? prev[j-1] : 0;
            int up = (j >= prev_l && j <= prev_r) ? prev[j] : 0;
            int v = std::max({0, diag + sub_score(a.seq[i-1], b.seq[j-1]), up - 6, cur[j-1] - 6});
            cur[j] = v; best = std::max(best, v);
        }
        prev_l = l; prev_r = r; std::swap(prev, cur);
    }
    return best;
}

float alignment_similarity(const Protein& a, const Protein& b, int half_width) {
    auto diagonals = seed_diagonals(a, b);
    static thread_local std::vector<int> prev, cur;
    int score = 0;
    for (int d : diagonals)
        score = std::max(score, banded_local(a, b, d, half_width, prev, cur));
    double denom = std::sqrt(static_cast<double>(a.self_score) * b.self_score);
    return denom > 0 ? static_cast<float>(score / denom) : 0.0f;
}

struct DSU {
    std::vector<uint32_t> p, size;
    explicit DSU(size_t n) : p(n), size(n, 1) { for (uint32_t i = 0; i < n; ++i) p[i] = i; }
    uint32_t find(uint32_t x) {
        uint32_t r = x;
        while (p[r] != r) r = p[r];
        while (p[x] != x) { uint32_t y = p[x]; p[x] = r; x = y; }
        return r;
    }
    void join(uint32_t a, uint32_t b) {
        a = find(a); b = find(b); if (a == b) return;
        if (size[a] < size[b]) std::swap(a, b);
        p[b] = a; size[a] += size[b];
    }
};

uint64_t genome_key(uint32_t protein, uint32_t genome) {
    return (static_cast<uint64_t>(protein) << 32) | genome;
}

std::vector<Edge> discover_edges(const std::vector<Protein>& ps, int threads) {
    const uint32_t n = static_cast<uint32_t>(ps.size());
    const bool large = n > 5000;
    const float candidate_min = 0.004f;
    size_t candidate_cap = 24;
    int alignment_band = n > 5000 ? 16 : 24;
    if (const char* s = std::getenv("SYLVAN_BAND")) {
        char* end = nullptr; long x = std::strtol(s, &end, 10);
        if (end != s && *end == '\0' && x >= 4 && x <= 256) alignment_band = static_cast<int>(x);
    }
    if (const char* s = std::getenv("SYLVAN_CANDIDATES")) {
        char* end = nullptr; unsigned long x = std::strtoul(s, &end, 10);
        if (end != s && *end == '\0' && x >= 4 && x <= 4096) candidate_cap = x;
    }
    uint32_t genome_count = 0;
    for (const auto& p : ps) genome_count = std::max(genome_count, p.genome + 1);
    std::vector<int> anchor_slot(genome_count, -1);
    if (n > 5000) {
        auto mix = [](uint64_t x) {
            x += 0x9e3779b97f4a7c15ULL;
            x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
            x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
            return x ^ (x >> 31);
        };
        std::vector<std::pair<uint64_t,uint32_t>> ranked;
        ranked.reserve(genome_count);
        for (uint32_t g = 0; g < genome_count; ++g) ranked.emplace_back(mix(g), g);
        size_t anchors = std::min<size_t>(16, ranked.size());
        std::partial_sort(ranked.begin(), ranked.begin() + anchors, ranked.end());
        for (size_t k = 0; k < anchors; ++k) anchor_slot[ranked[k].second] = static_cast<int>(k);
    }
    std::vector<std::vector<uint32_t>> posting(large ? 1160000 : 160000);
    for (uint32_t i = 0; i < n; ++i)
        for (uint32_t w : ps[i].words) posting[w].push_back(i);
    if (large) for (uint32_t i = 0; i < n; ++i)
        for (uint32_t w : ps[i].reduced_words) posting[w].push_back(i);

    std::atomic<uint32_t> next{0};
    std::vector<std::vector<Edge>> local(static_cast<size_t>(threads));
    auto worker = [&](int tid) {
        std::unordered_map<uint32_t, uint16_t> counts;
        counts.reserve(8192);
        while (true) {
            uint32_t i = next.fetch_add(1, std::memory_order_relaxed);
            if (i >= n) break;
            counts.clear();
            auto collect = [&](const std::vector<uint32_t>& features) {
              for (uint32_t w : features) {
                const auto& list = posting[w];
                if (list.size() > 768) continue;
                for (uint32_t j : list) if (ps[j].genome != ps[i].genome &&
                        (n > 5000 ? j != i : j > i)) {
                    auto it = counts.find(j);
                    if (it == counts.end()) counts.emplace(j, 1);
                    else if (it->second != 65535) ++it->second;
                }
              }
            };
            collect(ps[i].words);
            if (large) collect(ps[i].reduced_words);
            std::vector<Edge> row;
            row.reserve(counts.size());
            for (auto [j, common] : counts) {
                size_t fi = ps[i].words.size() + (large ? ps[i].reduced_words.size() : 0);
                size_t fj = ps[j].words.size() + (large ? ps[j].reduced_words.size() : 0);
                float denom = std::sqrt(static_cast<float>(fi) * fj);
                float score = denom > 0 ? common / denom : 0.0f;
                if (score >= candidate_min) row.push_back({i, j, score});
            }
            std::vector<Edge> anchor_best(16, {0, 0, -1.0f});
            if (n > 5000) for (const Edge& e : row) {
                int slot = anchor_slot[ps[e.b].genome];
                if (slot >= 0 && e.score > anchor_best[slot].score) anchor_best[slot] = e;
            }
            if (n > 5000 && row.size() > candidate_cap) {
                std::nth_element(row.begin(), row.begin() + candidate_cap, row.end(),
                    [](const Edge& a, const Edge& b) { return a.score > b.score; });
                row.resize(candidate_cap);
            }
            if (n > 5000) for (const Edge& e : anchor_best)
                if (e.score >= 0) row.push_back(e);
            local[tid].insert(local[tid].end(), row.begin(), row.end());
        }
    };
    std::vector<std::thread> pool;
    for (int t = 0; t < threads; ++t) pool.emplace_back(worker, t);
    for (auto& t : pool) t.join();
    size_t total = 0; for (auto& v : local) total += v.size();
    std::vector<Edge> edges; edges.reserve(total);
    for (auto& v : local) edges.insert(edges.end(), v.begin(), v.end());
    for (auto& e : edges) if (e.a > e.b) std::swap(e.a, e.b);
    std::sort(edges.begin(), edges.end(), [](const Edge& x, const Edge& y) {
        if (x.a != y.a) return x.a < y.a;
        if (x.b != y.b) return x.b < y.b;
        return x.score > y.score;
    });
    edges.erase(std::unique(edges.begin(), edges.end(), [](const Edge& x, const Edge& y) {
        return x.a == y.a && x.b == y.b;
    }), edges.end());
    next.store(0, std::memory_order_relaxed);
    pool.clear();
    for (int t = 0; t < threads; ++t) pool.emplace_back([&] {
        while (true) {
            uint32_t k = next.fetch_add(1, std::memory_order_relaxed);
            if (k >= edges.size()) break;
            Edge& e = edges[k];
            e.score = alignment_similarity(ps[e.a], ps[e.b], alignment_band);
        }
    });
    for (auto& t : pool) t.join();
    return edges;
}

void partition(const std::vector<Protein>& ps, uint32_t genomes, std::vector<Edge>& edges,
               DSU& dsu) {
    std::unordered_map<uint64_t, float> best;
    best.reserve(edges.size() * 2);
    for (const Edge& e : edges) {
        uint32_t ga = ps[e.a].genome, gb = ps[e.b].genome;
        auto ka = genome_key(e.a, gb), kb = genome_key(e.b, ga);
        auto ia = best.find(ka); if (ia == best.end()) best.emplace(ka, e.score); else ia->second = std::max(ia->second, e.score);
        auto ib = best.find(kb); if (ib == best.end()) best.emplace(kb, e.score); else ib->second = std::max(ib->second, e.score);
    }
    std::sort(edges.begin(), edges.end(), [](const Edge& x, const Edge& y) {
        if (x.score != y.score) return x.score > y.score;
        if (x.a != y.a) return x.a < y.a;
        return x.b < y.b;
    });
    (void)genomes;
    auto env_float = [](const char* name, float fallback) {
        const char* s = std::getenv(name); if (!s) return fallback;
        char* end = nullptr; float x = std::strtof(s, &end);
        return (end != s && *end == '\0') ? x : fallback;
    };
    const float min_score = env_float("SYLVAN_MIN_SCORE", ps.size() > 5000 ? 0.060f : 0.075f);
    const float ratio = env_float("SYLVAN_RATIO", 0.70f);
    std::vector<std::vector<uint32_t>> component_genomes(ps.size());
    for (uint32_t i = 0; i < ps.size(); ++i) component_genomes[i].push_back(ps[i].genome);
    for (const Edge& e : edges) {
        float ba = best[genome_key(e.a, ps[e.b].genome)];
        float bb = best[genome_key(e.b, ps[e.a].genome)];
        if (e.score < min_score || e.score + 1e-7f < ratio * ba ||
            e.score + 1e-7f < ratio * bb) continue;
        uint32_t ra = dsu.find(e.a), rb = dsu.find(e.b);
        if (ra == rb) continue;
        const auto& ca = component_genomes[ra]; const auto& cb = component_genomes[rb];
        size_t x = 0, y = 0, overlap = 0;
        while (x < ca.size() && y < cb.size()) {
            if (ca[x] < cb[y]) ++x;
            else if (cb[y] < ca[x]) ++y;
            else { ++overlap; ++x; ++y; }
        }
        if (std::min(ca.size(), cb.size()) >= 2 &&
            overlap * 5 >= std::min(ca.size(), cb.size()) * 4) continue;
        std::vector<uint32_t> merged;
        merged.reserve(ca.size() + cb.size());
        std::set_union(ca.begin(), ca.end(), cb.begin(), cb.end(), std::back_inserter(merged));
        dsu.join(ra, rb);
        uint32_t root = dsu.find(ra), old = root == ra ? rb : ra;
        component_genomes[root] = std::move(merged);
        component_genomes[old].clear();
    }
}

void attach_lineage_components(const std::vector<Protein>& ps, uint32_t genomes,
                               const std::vector<Edge>& edges, DSU& dsu) {
    // A duplication after the input root often leaves a second homologous component
    // in only one descendant clade.  An older duplicate instead tends to have broad
    // taxon coverage of its own.  Cautiously attach only a strict, small coverage
    // subset to a component covering at least twice as many input genomes.
    const uint32_t n = static_cast<uint32_t>(ps.size());
    float attach_score = 0.105f;
    if (const char* s = std::getenv("SYLVAN_ATTACH_SCORE")) {
        char* end = nullptr; float x = std::strtof(s, &end);
        if (end != s && *end == '\0') attach_score = x;
    }
    std::vector<std::vector<uint32_t>> coverage(n);
    for (uint32_t i = 0; i < n; ++i) coverage[dsu.find(i)].push_back(ps[i].genome);
    for (auto& v : coverage) {
        std::sort(v.begin(), v.end());
        v.erase(std::unique(v.begin(), v.end()), v.end());
    }
    struct Choice { float score = 0; uint32_t target = 0; };
    std::vector<Choice> choice(n);
    for (const Edge& e : edges) {
        uint32_t a = dsu.find(e.a), b = dsu.find(e.b);
        if (a == b) continue;
        auto consider = [&](uint32_t small, uint32_t large) {
            const auto& s = coverage[small]; const auto& l = coverage[large];
            if (s.empty() || s.size() * 2 > genomes || l.size() < s.size() * 2) return;
            if (!std::includes(l.begin(), l.end(), s.begin(), s.end())) return;
            if (e.score >= attach_score && e.score > choice[small].score)
                choice[small] = {e.score, large};
        };
        consider(a, b); consider(b, a);
    }
    std::vector<uint32_t> order(n);
    for (uint32_t i = 0; i < n; ++i) order[i] = i;
    std::sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) {
        if (choice[a].score != choice[b].score) return choice[a].score > choice[b].score;
        return a < b;
    });
    for (uint32_t small : order) if (choice[small].score > 0)
        dsu.join(small, choice[small].target);
}

void write_output(const std::string& path, const std::vector<Protein>& ps, DSU& dsu) {
    std::ofstream out(path);
    if (!out) throw std::runtime_error("cannot create output: " + path);
    std::unordered_map<uint32_t, uint32_t> label;
    uint32_t next = 1;
    for (uint32_t i = 0; i < ps.size(); ++i) {
        uint32_t r = dsu.find(i);
        auto [it, inserted] = label.emplace(r, next);
        if (inserted) ++next;
        out << "SOG" << it->second << '\t' << ps[i].id << '\n';
    }
    if (!out) throw std::runtime_error("failed while writing output");
}

int parse_threads(const char* s) {
    char* end = nullptr;
    long x = std::strtol(s, &end, 10);
    if (!s[0] || *end || x < 1 || x > 65536) throw std::runtime_error("invalid thread count");
    return static_cast<int>(x);
}

} // namespace

int main(int argc, char** argv) {
    try {
        if (argc != 4) { std::cerr << "usage: sylvanog <proteomes.tar> <out.tsv> <threads>\n"; return 2; }
        int threads = parse_threads(argv[3]);
        uint32_t genomes = 0;
        auto proteins = read_tar(argv[1], genomes);
        std::atomic<uint32_t> next{0};
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) pool.emplace_back([&] {
            while (true) { uint32_t i = next.fetch_add(1); if (i >= proteins.size()) break; make_words(proteins[i]); }
        });
        for (auto& t : pool) t.join();
        auto edges = discover_edges(proteins, threads);
        DSU dsu(proteins.size());
        partition(proteins, genomes, edges, dsu);
        attach_lineage_components(proteins, genomes, edges, dsu);
        write_output(argv[2], proteins, dsu);
    } catch (const std::exception& e) {
        std::cerr << "sylvanog: " << e.what() << '\n';
        return 1;
    }
    return 0;
}
