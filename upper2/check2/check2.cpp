// check2.cpp: independent replay of a "SEARCH v1" file (PROOF.md sections 2 to 5).
//
// Build:  g++ -O3 -march=native -fopenmp -o check2 check2.cpp
// Run:    check2 SEARCHFILE CONSTSFILE I0 I1 > out.txt
//         (nodes i = I0..I1, t_i = i^2/1024; constants from nodes2.py)
//
// Arithmetic: unsigned fixed point, a value v in [0,1] is represented by an integer >= v * 2^51
// (FRAC = 51 fractional bits, so 1.0 = 2^51 < 2^52 fits the 52-bit multiplier of AVX-512 IFMA).
// Products of two such integers are accumulated EXACTLY (split into the low 52 bits and the
// bits >= 52, as vpmadd52luq / vpmadd52huq do; the scalar fallback does the same split), and
// rounded up once per state. Every stored quantity is an upper bound of the exact quantity of
// recursion (3). No floating point is used in the certified path (double is used only to print
// human readable values next to the exact integers, and for a first guess of an integer sqrt).

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <vector>
#include <string>
#include <algorithm>
#include <chrono>
#include <omp.h>
#if defined(__AVX512IFMA__) && defined(__AVX512F__)
#include <immintrin.h>
#define USE_IFMA 1
#else
#define USE_IFMA 0
#endif

typedef uint64_t u64;
typedef unsigned __int128 u128;
typedef int64_t i64;

#ifndef BATCH
#define BATCH 16
#endif
static const int B = BATCH;
static_assert(BATCH % 8 == 0, "BATCH must be a multiple of 8");
#define FRAC 51
static const u64 ONE = 1ULL << FRAC;
static const u64 MASK52 = (1ULL << 52) - 1;
#ifndef PFD
#define PFD 8      // prefetch distance (row entries) for the power table
#endif
static const uint16_t INF16 = 0xFFFF;

static void die(const char* msg, long long a = 0, long long b = 0) {
    fprintf(stderr, "REJECT/ERROR: %s (%lld %lld)\n", msg, a, b);
    printf("REJECT %s (%lld %lld)\n", msg, a, b);
    exit(1);
}

static double now() {
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

// ---------------------------------------------------------------- exact integer helpers
static u64 isqrt_u64(u64 n) {
    // first guess from floating point, then exact integer correction
    u64 r = (u64)__builtin_sqrtl((long double)n);
    while (r > 0 && (u128)r * r > n) r--;
    while ((u128)(r + 1) * (r + 1) <= n) r++;
    return r;
}

// ceil(x * y / 2^126) for x, y <= 2^126
static u128 mulup126(u128 x, u128 y) {
    u64 x0 = (u64)x, x1 = (u64)(x >> 64), y0 = (u64)y, y1 = (u64)(y >> 64);
    u128 p00 = (u128)x0 * y0, p01 = (u128)x0 * y1, p10 = (u128)x1 * y0, p11 = (u128)x1 * y1;
    u64 r0 = (u64)p00;
    u128 mid = (p00 >> 64) + (u128)(u64)p01 + (u128)(u64)p10;
    u64 r1 = (u64)mid;
    u128 hi = (mid >> 64) + (p01 >> 64) + (p10 >> 64) + p11;
    u64 r2 = (u64)hi, r3 = (u64)(hi >> 64);
    if (r3 >> 62) die("mulup126 overflow");
    u128 q = ((u128)r3 << 66) | ((u128)r2 << 2) | (u128)(r1 >> 62);
    bool rem = (r0 != 0) || ((r1 & ((1ULL << 62) - 1)) != 0);
    return q + (rem ? 1 : 0);
}

// ceil(x * y / 2^51) for x, y <= 2^51
static inline u64 mulup51(u64 x, u64 y) {
    u128 p = (u128)x * y;
    return (u64)((p + (u128)(ONE - 1)) >> FRAC);
}

// ceil(x / 2^75) for a 126-bit constant, giving a 51-bit fixed point upper bound
static inline u64 from126(u128 x) {
    u128 q = x >> 75;
    if (x & ((((u128)1) << 75) - 1)) q++;
    return (u64)q;
}

// Full 256-bit product of two 128-bit integers, limbs little endian.
static inline void mul256(u128 x, u128 y, u64 r[4]) {
    u64 x0 = (u64)x, x1 = (u64)(x >> 64), y0 = (u64)y, y1 = (u64)(y >> 64);
    u128 p00 = (u128)x0 * y0, p01 = (u128)x0 * y1, p10 = (u128)x1 * y0, p11 = (u128)x1 * y1;
    r[0] = (u64)p00;
    u128 mid = (p00 >> 64) + (u128)(u64)p01 + (u128)(u64)p10;
    r[1] = (u64)mid;
    u128 hi = (mid >> 64) + (p01 >> 64) + (p10 >> 64) + p11;   // no overflow: x*y < 2^256
    r[2] = (u64)hi;
    r[3] = (u64)(hi >> 64);
}

// Exact sum of products in units 2^-102 is "tot" (tot < 2^127); omd126 >= (1 - e^{-t delta}) * 2^126.
// finish = min(ONE, pe + ceil(omd126 * tot / 2^177)), pe in units 2^-51 (177 = 102 + 126 - 51).
static inline u64 finish(u64 pe, u128 omd126, u128 tot) {
    u64 r[4];
    mul256(omd126, tot, r);
    // shift right by 177 = 2*64 + 49
    if (r[3] >> 49) return ONE;                    // quotient >= 2^64: cap
    u64 q = (r[2] >> 49) | (r[3] << 15);
    bool rem = r[0] != 0 || r[1] != 0 || (r[2] & ((1ULL << 49) - 1)) != 0;
    u128 v = (u128)q + (rem ? 1 : 0) + pe;
    return v >= (u128)ONE ? ONE : (u64)v;          // a failure probability is <= 1
}
// accumulators: lo = sum of low 52 bits of the products, hi = sum of the bits >= 52
static inline u128 combine(u64 lo, u64 hi) { return ((u128)hi << 52) + lo; }

// ---------------------------------------------------------------- tokenizer
struct Reader {
    std::vector<char> buf;
    size_t pos = 0;
    void load(const char* fn) {
        FILE* f = fopen(fn, "rb");
        if (!f) die("cannot open file");
        fseek(f, 0, SEEK_END);
        long n = ftell(f);
        fseek(f, 0, SEEK_SET);
        buf.resize(n + 1);
        if (n > 0 && fread(buf.data(), 1, n, f) != (size_t)n) die("read error");
        buf[n] = 0;
        fclose(f);
    }
    bool eof() {
        while (pos < buf.size() && (buf[pos] == ' ' || buf[pos] == '\n' || buf[pos] == '\r' || buf[pos] == '\t')) pos++;
        return pos >= buf.size() || buf[pos] == 0;
    }
    std::string word() {
        if (eof()) die("unexpected end of file");
        size_t s = pos;
        while (pos < buf.size() && buf[pos] && !(buf[pos] == ' ' || buf[pos] == '\n' || buf[pos] == '\r' || buf[pos] == '\t')) pos++;
        return std::string(buf.data() + s, pos - s);
    }
    long long integer() {
        if (eof()) die("unexpected end of file");
        bool neg = false;
        if (buf[pos] == '-') { neg = true; pos++; }
        if (!(buf[pos] >= '0' && buf[pos] <= '9')) die("expected integer at byte", (long long)pos);
        long long v = 0;
        int nd = 0;
        while (buf[pos] >= '0' && buf[pos] <= '9') {
            v = v * 10 + (buf[pos] - '0');
            pos++;
            if (++nd > 15) die("integer too long");
        }
        char ch = buf[pos];
        if (!(ch == 0 || ch == ' ' || ch == '\n' || ch == '\r' || ch == '\t')) die("bad character after integer", (long long)pos);
        return neg ? -v : v;
    }
    void expect(const char* w) {
        std::string s = word();
        if (s != w) die(("expected token " + std::string(w) + " got " + s).c_str());
    }
};

static u128 parse_u128(const char* s) {
    u128 v = 0;
    for (; *s; s++) {
        if (*s < '0' || *s > '9') die("bad u128");
        v = v * 10 + (*s - '0');
    }
    return v;
}

// ---------------------------------------------------------------- problem data
static int N, S, H, XN, MOVES, S2, NL, R;     // NL = XN*N coarse codes, R = 2N+1 rank stride
static long long M;
static std::vector<i64> Lt, Ut;                // L_l, U_l, padded with zeros
static std::vector<int> Kc_start, Kc_len;      // K(c) canonical (ascending code) order
static std::vector<int> Kc_code;
static std::vector<int> kidx;                  // kidx[c*NL + code] = index in K(c) or -1
static std::vector<long long> base;            // base[a*N+b] = first state index of (a,b)
static long long NSTATES;
static std::vector<int> F1list;                // fine codes i*H+j
static std::vector<std::vector<int>> pi2(0), piO(0);
static std::vector<char> has2;
static std::vector<uint16_t> rank2, rankO;     // [(a*N+b)*(XN*R) + i*R + r]

static inline bool inK(int c, int i, int j) {
    if (i < 0 || i >= XN || j < 0 || j >= N) return false;
    long long dx = std::abs(c - i) + 1, dy = j + 1;
    return dx * dx + dy * dy <= (long long)N * N;
}
static inline bool inR2(int c, int d, int i, int j) {
    if (!inK(c, i, j)) return false;
    return (long long)i * i + (long long)(d + j) * (d + j) >= (long long)N * N;
}
static inline bool inR1(int i, int j) {
    return i >= 0 && j >= 0 && (long long)(i + 1) * (i + 1) + (long long)(j + 1) * (j + 1) <= (long long)H * H;
}

static void read_search(const char* fn) {
    Reader rd;
    rd.load(fn);
    rd.expect("SEARCH"); rd.expect("v1");
    rd.expect("N"); N = (int)rd.integer();
    rd.expect("S"); S = (int)rd.integer();
    rd.expect("XN"); XN = (int)rd.integer();
    rd.expect("MOVES"); MOVES = (int)rd.integer();
    if (N < 2 || N > 200 || S < 1 || S > 200) die("bad N or S", N, S);
    if (XN < 1 || XN > 2 * N) die("XN must satisfy 1 <= XN <= 2N (window x < 2)", XN, N);
    if (MOVES < 3 || MOVES > 8) die("MOVES must be in 3..8 (window y <= 9)", MOVES);
    H = S * N; M = (long long)H * H; S2 = S * S; NL = XN * N; R = 2 * N + 1;
    if (XN * N >= 65535) die("too many coarse cells");

    // tables L_l, U_l: 128 H h(l/H) = sqrt(16384 (H^2 - l^2))
    int PAD = 4 * H + 8;
    Lt.assign(PAD, 0); Ut.assign(PAD, 0);
    for (int l = 0; l < H; l++) {
        u64 v = 16384ULL * (u64)((long long)H * H - (long long)l * l);
        u64 s = isqrt_u64(v);
        Lt[l] = (i64)s;
        Ut[l] = (i64)(s * s == v ? s : s + 1);
    }

    // K(c)
    Kc_start.assign(XN, 0); Kc_len.assign(XN, 0);
    kidx.assign((size_t)XN * NL, -1);
    for (int c = 0; c < XN; c++) {
        Kc_start[c] = (int)Kc_code.size();
        for (int code = 0; code < NL; code++) {
            int i = code / N, j = code % N;
            if (inK(c, i, j)) {
                kidx[(size_t)c * NL + code] = (int)Kc_code.size() - Kc_start[c];
                Kc_code.push_back(code);
            }
        }
        Kc_len[c] = (int)Kc_code.size() - Kc_start[c];
    }
    base.assign((size_t)NL + 1, 0);
    long long acc = 0;
    for (int a = 0; a < XN; a++)
        for (int b = 0; b < N; b++) { base[a * N + b] = acc; acc += Kc_len[a]; }
    base[NL] = acc;
    NSTATES = acc;

    // F1
    rd.expect("F1");
    long long m1 = rd.integer();
    long long nR1 = 0;
    for (int i = 0; i < H; i++) for (int j = 0; j < H; j++) if (inR1(i, j)) nR1++;
    if (m1 != nR1) die("F1 length differs from |R_1|", m1, nR1);
    std::vector<char> seen((size_t)H * H, 0);
    F1list.resize(m1);
    for (long long k = 0; k < m1; k++) {
        long long x = rd.integer();
        if (x < 0 || x >= (long long)H * H) die("F1 code out of range", x);
        int i = (int)(x / H), j = (int)(x % H);
        if (!inR1(i, j)) die("F1 cell not in R_1", i, j);
        if (seen[x]) die("F1 duplicate cell", i, j);
        seen[x] = 1;
        F1list[k] = (int)x;
    }

    // L lists
    pi2.assign(NL, std::vector<int>());
    piO.assign(NL, std::vector<int>());
    has2.assign(NL, 0);
    std::vector<char> hasO(NL, 0);
    std::vector<int> mark(NL, -1);
    int stamp = 0;
    long long nl2 = 0, nlO = 0;
    while (!rd.eof()) {
        rd.expect("L");
        long long ma = rd.integer(), mb = rd.integer(), c = rd.integer(), d = rd.integer(), n = rd.integer();
        bool is2;
        if (ma == 2 && mb == 2) {
            is2 = true;
            if (c < 0 || d < 0 || c * c + d * d >= (long long)N * N) die("L 2 2 label not a first-move label", c, d);
            if (has2[c * N + d]) die("duplicate L 2 2 list", c, d);
            has2[c * N + d] = 1;
            nl2++;
        } else if (ma == 3 && mb == MOVES) {
            is2 = false;
            if (c < 0 || c >= XN || d < 0 || d >= N) die("L 3 MOVES label out of range", c, d);
            if (hasO[c * N + d]) die("duplicate L 3 MOVES list", c, d);
            hasO[c * N + d] = 1;
            nlO++;
        } else {
            die("unexpected L line move range", ma, mb);
        }
        stamp++;
        std::vector<int>& lst = is2 ? pi2[c * N + d] : piO[c * N + d];
        if (n < 0 || n > NL) die("bad list length", n);
        lst.resize(n);
        for (long long k = 0; k < n; k++) {
            long long x = rd.integer();
            if (x < 0 || x >= NL) die("list code out of range", x);
            int i = (int)(x / N), j = (int)(x % N);
            bool ok = is2 ? inR2((int)c, (int)d, i, j) : inK((int)c, i, j);
            if (!ok) die("list cell not in its candidate set", c * 100000 + d, x);
            if (mark[x] == stamp) die("duplicate cell in list", c * 100000 + d, x);
            mark[x] = stamp;
            lst[k] = (int)x;
        }
        // count of candidate set must equal n
        long long cnt = 0;
        for (int code = 0; code < NL; code++) {
            int i = code / N, j = code % N;
            if (is2 ? inR2((int)c, (int)d, i, j) : inK((int)c, i, j)) cnt++;
        }
        if (cnt != n) die("list is not a full permutation of its candidate set", c * 100000 + d, n);
    }
    for (int c = 0; c < XN; c++)
        for (int d = 0; d < N; d++)
            if (!hasO[c * N + d]) die("missing L 3 MOVES list", c, d);
    long long missing2_empty = 0;
    for (int c = 0; c < N; c++)
        for (int d = 0; d < N; d++) {
            if (c * c + d * d >= N * N) continue;
            if (!has2[c * N + d]) {
                bool empty = true;
                for (int code = 0; code < NL && empty; code++)
                    if (inR2(c, d, code / N, code % N)) empty = false;
                if (!empty) die("missing L 2 2 list for a label with non-empty R_2", c, d);
                missing2_empty++;
            }
        }
    printf("INPUT N %d S %d H %d M %lld XN %d MOVES %d |R1| %lld lists_L22 %lld (absent empty %lld) lists_L3 %lld\n",
           N, S, H, M, XN, MOVES, m1, nl2, missing2_empty, nlO);
    printf("CHECK all lists are permutations of their candidate sets: OK\n");

    // rank tables
    size_t RS = (size_t)XN * R;
    rankO.assign((size_t)NL * RS, INF16);
    rank2.assign((size_t)N * N * RS, INF16);
    for (int ab = 0; ab < NL; ab++) {
        const std::vector<int>& l = piO[ab];
        for (size_t k = 0; k < l.size(); k++) {
            int i = l[k] / N, r = l[k] % N;
            rankO[(size_t)ab * RS + (size_t)i * R + r] = (uint16_t)k;
        }
    }
    for (int a = 0; a < N; a++)
        for (int b = 0; b < N; b++) {
            const std::vector<int>& l = pi2[a * N + b];
            for (size_t k = 0; k < l.size(); k++) {
                int i = l[k] / N, r = l[k] % N;
                rank2[(size_t)(a * N + b) * RS + (size_t)i * R + r] = (uint16_t)k;
            }
        }
}

// ---------------------------------------------------------------- probe areas, formula (2)
// Direct evaluation: f = floor((1/128) sum_l min(2 b_l, (x + b_l - a_l)_+)), b_l = Lt[l + off]
static i64 f_direct(const int32_t* A, int off, i64 x) {
    i64 s = 0;
    for (int l = 0; l < H; l++) {
        i64 b = Lt[l + off];
        i64 v = x + b - A[l];
        if (v < 0) v = 0;
        if (v > 2 * b) v = 2 * b;
        s += v;
    }
    return s / 128;   // s >= 0: floor
}

static void barrier3(int a, int c, int d, int E, int32_t* A) {
    for (int l = 0; l < H; l++) {
        i64 v = Ut[l + S * c];
        i64 w = Ut[l + S * a] - 128LL * S * d;
        i64 z = Ut[l] - 128LL * S * E;
        if (w > v) v = w;
        if (z > v) v = z;
        A[l] = (int32_t)v;
    }
}
static void barrier2(int c, int d, int32_t* A) {
    for (int l = 0; l < H; l++) {
        i64 v = Ut[l + S * c];
        i64 z = Ut[l] - 128LL * S * d;
        A[l] = (int32_t)(z > v ? z : v);
    }
}

// Exact evaluation of f(i,j) for all coarse j = 0..N-1 and i in [ilo, ihi) (i < N), for a barrier A.
// For b >= 0:  min(2b, (x + b - A)_+) = (x - (A - b))_+ - (x - (A + b))_+,
// so G(x) = sum_l min(...) is a sum of signed ramps (x - p)_+ with integer breakpoints p, and
//   G(x_j) = x_j * C_j - D_j,   C_j = sum of signs, D_j = sum of signed p, over breakpoints p < x_j.
// Each breakpoint is put in the bucket of the first j with x_j = 128 S j > p (bucket table BK, exact
// integer division done once per possible value), C and D are packed in one int64 as C*2^40 + D
// (|D| < 2^39), and prefix sums over j give every G(x_j) exactly. f = floor(G / 128).
static std::vector<uint8_t> BK;     // BK[p + 128H] = min(N, max(0, floor(p / (128 S)) + 1))
static int BKOFF, BKLEN;
static void init_buckets() {
    BKOFF = 128 * H;
    BKLEN = 128 * H * 4 + 8;
    BK.assign(BKLEN, 0);
    const i64 step = 128LL * S;
    for (int u = 0; u < BKLEN; u++) {
        i64 p = (i64)u - BKOFF;
        i64 q = (p >= 0) ? p / step : -((-p + step - 1) / step);   // floor(p / step)
        i64 jb = q + 1;
        if (jb < 0) jb = 0;
        if (jb > N) jb = N;
        BK[u] = (uint8_t)jb;
    }
}
// writes ft[i*N + j] for i in [ilo, ihi) intersected with [0, N)
static void ftable(const int32_t* A, int ilo, int ihi, int* ft) {
    const i64 step = 128LL * S;
    const i64 ONE40 = (i64)1 << 40;
    if (ihi > N) ihi = N;
    if (ilo < 0) ilo = 0;
    i64 hist[512];
    if (N + 1 > 512) die("N too large for hist");
    const uint8_t* bk = BK.data() + BKOFF;
    for (int i = ilo; i < ihi; i++) {
        int off = 1 + S * (i + 1);
        int lim = H - off;          // b_l = L_{l+off} > 0 only for l + off < H
        for (int j = 0; j <= N; j++) hist[j] = 0;
        const i64* Lp = Lt.data() + off;
        for (int l = 0; l < lim; l++) {
            i64 b = Lp[l];
            i64 p1 = A[l] - b, p2 = A[l] + b;
            hist[bk[p1]] += ONE40 + p1;
            hist[bk[p2]] -= ONE40 + p2;
        }
        i64 V = 0;
        for (int j = 0; j < N; j++) {
            V += hist[j];
            i64 C = (V + ((i64)1 << 39)) >> 40;
            i64 D = V - C * ONE40;
            i64 G = step * j * C - D;
            if (G < 0) die("negative G");
            i64 f = G / 128;
            if (f > 2 * M) die("f > 2M");
            ft[i * N + j] = (int)f;
        }
    }
}

// Per-thread cache of area tables keyed by the full barrier array (f depends on (a,c,d,E) only
// through the barrier a_l). A hit requires the stored barrier to be identical, so reuse is exact.
struct FCache {
    std::vector<int32_t> bars;   // entry e: H ints
    std::vector<int> tabs;       // entry e: N*N + 1 ints (the last one is 0, used for i >= N)
    std::vector<int> slot;       // open addressing, -1 = empty
    std::vector<u64> hsh;
    int n = 0, cap = 0, mask = 0;
    long long hits = 0, misses = 0;
    void init(int capacity) {
        cap = capacity; n = 0;
        int sz = 1; while (sz < 4 * cap) sz <<= 1;
        mask = sz - 1;
        slot.assign(sz, -1);
        bars.resize((size_t)cap * H);
        tabs.resize((size_t)cap * (N * N + 1));
        hsh.resize(cap);
    }
    void clear() { if (n) { std::fill(slot.begin(), slot.end(), -1); n = 0; } }
    const int* get(const int32_t* A, int ilo, int ihi) {
        u64 h = 1469598103934665603ULL;
        for (int l = 0; l < H; l++) { h ^= (u64)(uint32_t)A[l]; h *= 1099511628211ULL; }
        h ^= (u64)ilo * 0x9E3779B97F4A7C15ULL ^ (u64)ihi * 0xC2B2AE3D27D4EB4FULL;
        int pos = (int)(h & mask);
        while (slot[pos] >= 0) {
            int e = slot[pos];
            if (hsh[e] == h && memcmp(bars.data() + (size_t)e * H, A, H * sizeof(int32_t)) == 0) {
                hits++;
                return tabs.data() + (size_t)e * (N * N + 1);
            }
            pos = (pos + 1) & mask;
        }
        misses++;
        if (n == cap) { clear(); return get(A, ilo, ihi); }
        int e = n++;
        memcpy(bars.data() + (size_t)e * H, A, H * sizeof(int32_t));
        hsh[e] = h;
        int* ft = tabs.data() + (size_t)e * (N * N + 1);
        // all rows outside [ilo, ihi) are never read for this group; fill them with 0 anyway
        std::fill(ft, ft + N * N + 1, 0);
        ftable(A, ilo, ihi, ft);
        slot[pos] = e;
        return ft;
    }
};

// ---------------------------------------------------------------- main recursion
struct Consts { int i; u128 q126, omdc126, omdf126, e126; };

static u64* aalloc(size_t n) {
    size_t bytes = ((n * sizeof(u64) + 63) / 64) * 64;
    u64* p = (u64*)aligned_alloc(64, bytes);
    if (!p) die("out of memory");
    return p;
}

int main(int argc, char** argv) {
    if (argc < 5) { fprintf(stderr, "usage: %s search consts I0 I1 [selftest_samples]\n", argv[0]); return 2; }
    double t0 = now();
    read_search(argv[1]);
    init_buckets();
    int I0 = atoi(argv[3]), I1 = atoi(argv[4]);
    long long nself = argc > 5 ? atoll(argv[5]) : 3000;
    printf("READ time %.1f s, threads %d, BATCH %d, FRAC %d, kernel %s\n", now() - t0, omp_get_max_threads(), B,
           FRAC, USE_IFMA ? "AVX-512 IFMA" : "scalar");

    // consts
    std::vector<Consts> cs;
    {
        FILE* f = fopen(argv[2], "r");
        if (!f) die("cannot open consts");
        char line[4096];
        int cN = -1, cS = -1;
        while (fgets(line, sizeof line, f)) {
            if (line[0] == '#') {
                char* p = strstr(line, " N ");
                if (p) cN = atoi(p + 3);
                p = strstr(line, " S ");
                if (p) cS = atoi(p + 3);
                continue;
            }
            char a[64], b[128], c[128], d[128], e[128];
            if (sscanf(line, "%63s %127s %127s %127s %127s", a, b, c, d, e) != 5) continue;
            Consts k;
            k.i = atoi(a); k.q126 = parse_u128(b);
            k.omdc126 = parse_u128(c); k.omdf126 = parse_u128(d); k.e126 = parse_u128(e);
            cs.push_back(k);
        }
        fclose(f);
        if (cN != N || cS != S) die("consts file is for other N, S", cN, cS);
    }
    std::vector<Consts> nodes;
    for (auto& k : cs) if (k.i >= I0 && k.i <= I1) nodes.push_back(k);
    if (nodes.empty()) die("no nodes in range");

    long long maxK = 0;
    for (int c = 0; c < XN; c++) maxK = std::max<long long>(maxK, Kc_len[c]);
    if (maxK > 4096) die("row too long for the 64-bit low accumulators", maxK);
    long long n1 = (long long)F1list.size();
    long long PMAX = std::max<long long>((long long)S2 * maxK, n1) + 2 * M + 2;
    printf("STATES %lld (per level), maxK %lld, power table entries %lld\n", NSTATES, maxK, PMAX);
    double memGB = (2.0 * NSTATES * B * 8 + 2.0 * PMAX * B * 8 + NL * 8.0 * B) / 1e9;
    printf("MEMORY main arrays per batch about %.2f GB (plus rank tables %.2f GB)\n", memGB,
           (rankO.size() + rank2.size()) * 2.0 / 1e9);
    fflush(stdout);

    // ---- self test of the exact f method against the direct sum (random barriers)
    {
        std::vector<int32_t> A(H);
        std::vector<int> ft(N * N + 1, 0);
        u64 rs = 88172645463325252ULL;
        auto rnd = [&]() { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs; };
        long long bad = 0, tested = 0;
        for (long long it = 0; it < nself; it++) {
            int c = (int)(rnd() % XN), d = (int)(rnd() % N), a = (int)(rnd() % XN), E = (int)(rnd() % (N + 1));
            barrier3(a, c, d, E, A.data());
            ftable(A.data(), 0, N, ft.data());
            int i = (int)(rnd() % N);
            for (int j = 0; j < N; j++) {
                i64 fd = f_direct(A.data(), 1 + S * (i + 1), 128LL * S * j);
                if (fd != ft[i * N + j]) bad++;
                tested++;
            }
        }
        printf("SELFTEST probe-area prefix method vs direct sum: %lld values, %lld mismatches\n", tested, bad);
        if (bad) die("selftest failed");
    }

    // ---- move-2 rows and fine row: areas by direct sums (exact integers)
    std::vector<std::vector<int>> f2(NL);
    #pragma omp parallel
    {
        std::vector<int32_t> A(H);
        #pragma omp for schedule(dynamic, 1)
        for (int cd = 0; cd < N * N; cd++) {
            int c = cd / N, d = cd % N;
            if (!has2[c * N + d]) continue;
            barrier2(c, d, A.data());
            const std::vector<int>& l = pi2[c * N + d];
            f2[c * N + d].resize(l.size());
            for (size_t k = 0; k < l.size(); k++) {
                int i = l[k] / N, j = l[k] % N;
                i64 f = 0;
                if (i < N) f = f_direct(A.data(), 1 + S * (i + 1), 128LL * S * j);
                if (f > 2 * M) die("f > 2M");
                f2[c * N + d][k] = (int)f;
            }
        }
    }
    std::vector<int> f1(n1);
    {
        std::vector<int32_t> A(H);
        for (int l = 0; l < H; l++) A[l] = Ut[l];
        #pragma omp parallel for schedule(static)
        for (long long k = 0; k < n1; k++) {
            int i = F1list[k] / H, j = F1list[k] % H;
            i64 f = f_direct(A.data(), i + 2, 128LL * j);
            if (f > 2 * M) die("f > 2M");
            f1[k] = (int)f;
        }
    }
    printf("AREAS move 1 and move 2 done at %.1f s\n", now() - t0);
    fflush(stdout);

    // ---- main arrays (64-byte aligned)
    u64* Va = aalloc((size_t)NSTATES * B);
    u64* Vb = aalloc((size_t)NSTATES * B);
    u64* P = aalloc((size_t)PMAX * B);
    u64* Pcol = aalloc((size_t)PMAX * B);
    u64* V2 = aalloc((size_t)NL * B);

    long long rowsum[16] = {0}, rowmax[16] = {0};

    for (size_t bs = 0; bs < nodes.size(); bs += B) {
        double tb = now();
        int nb = (int)std::min<size_t>(B, nodes.size() - bs);
        Consts nd[B];
        for (int t = 0; t < B; t++) nd[t] = nodes[bs + std::min(t, nb - 1)];   // pad with the last node
        // power tables: P[n*B+t] >= q^n * 2^51, built at 126 bits with upward rounding
        // (column per node in Pcol, then transposed to node-interleaved rows)
        #pragma omp parallel for schedule(dynamic, 1)
        for (int t = 0; t < B; t++) {
            u128 x = (u128)1 << 126;
            u64* col = Pcol + (size_t)t * PMAX;
            for (long long n = 0; n < PMAX; n++) {
                col[n] = from126(x);
                x = mulup126(x, nd[t].q126);
            }
        }
        #pragma omp parallel for schedule(static)
        for (long long n = 0; n < PMAX; n++)
            for (int t = 0; t < B; t++) P[(size_t)n * B + t] = Pcol[(size_t)t * PMAX + n];
        double tp = now() - tb;
        u128 omdc[B], omdf[B];      // kept at 126 bits: the fine row has 64841 terms and omd ~ 1e-6
        for (int t = 0; t < B; t++) { omdc[t] = nd[t].omdc126; omdf[t] = nd[t].omdf126; }

        u64* Vnext = Va;
        u64* Vcur = Vb;
        #pragma omp parallel for schedule(static)
        for (long long s = 0; s < NSTATES * B; s++) { Vnext[s] = ONE; Vcur[s] = ONE; }   // V_{MOVES+1} = 1

        for (int m = MOVES; m >= 3; m--) {
            double tm = now();
            long long rs_sum = 0, rs_max = 0, nft = 0, nmiss = 0;
            #pragma omp parallel reduction(+:rs_sum,nft,nmiss) reduction(max:rs_max)
            {
                FCache fc; fc.init(2048);   // at most 1387 distinct barriers per group at N = 48
                std::vector<int32_t> Abar(H);
                alignas(64) u64 lo[B];
                alignas(64) u64 hi[B];
                std::vector<u64> ent;     // packed list entry: ro = i*R + j | j << 16 | cc << 32 | ki << 48
                std::vector<int> rown(maxK + 1), rowv(maxK + 1);
                #pragma omp for schedule(dynamic, 1)
                for (int g = NL - 1; g >= 0; g--) {
                    const int c = g / N, d = g % N;
                    const std::vector<int>& lst = piO[g];
                    const int nlst = (int)lst.size();
                    ent.resize(nlst);
                    for (int k = 0; k < nlst; k++) {
                        u64 i = lst[k] / N, j = lst[k] % N;
                        u64 cc = i < (u64)N ? (u64)lst[k] : (u64)(N * N);   // index into the area table (N*N: f = 0)
                        u64 ki = (u64)kidx[(size_t)c * NL + lst[k]];
                        u64 ro = i * R + j;
                        ent[k] = ro | (j << 16) | (cc << 32) | (ki << 48);
                    }
                    const u64* Vblk = Vnext + (size_t)base[c * N + d] * B;
                    const int ilo = c - N + 1, ihi = c + N;   // every cell of K(c) has |i - c| < N
                    fc.clear();
                    for (int a = 0; a < XN; a++) {
                        const int kcd = kidx[(size_t)a * NL + g];
                        if (kcd < 0) continue;              // (c,d) not in K(a)
                        int lastE = -1;
                        const int* ft = nullptr;
                        for (int b = 0; b < N; b++) {
                            const uint16_t* rk;
                            if (m == 3) {
                                if (a * a + b * b >= N * N || !has2[a * N + b]) continue;
                                rk = rank2.data() + (size_t)(a * N + b) * XN * R;
                            } else {
                                rk = rankO.data() + (size_t)(a * N + b) * XN * R;
                            }
                            const int rc = rk[c * R + d];
                            if (rc == INF16) continue;      // (c,d) not in the list of move m-1 from (a,b)
                            const int E = std::min(b + d, N);
                            if (E != lastE) {
                                barrier3(a, c, d, E, Abar.data());
                                ft = fc.get(Abar.data(), ilo, ihi);
                                lastE = E;
                                nft++;
                            }
                            const int jmin = N - b - d;      // F1: b + d + j >= N
                            long long k = 0;
#if USE_IFMA
                            __m512i alo[B / 8], ahi[B / 8];
                            for (int v = 0; v < B / 8; v++) { alo[v] = _mm512_setzero_si512(); ahi[v] = _mm512_setzero_si512(); }
#else
                            for (int t = 0; t < B; t++) { lo[t] = 0; hi[t] = 0; }
#endif
                            // pass 1 (branch free): the row = cells of pi_O(c,d) passing F1 and F2,
                            // with their exponent n = S^2 k + f and their V_{m+1} slot
                            const uint16_t* rkd = rk + d;
                            const u64* en = ent.data();
                            for (int e = 0; e < nlst; e++) {
                                const u64 w = en[e];
                                const int j = (int)((w >> 16) & 0xFFFF);
                                uint32_t two;                                   // F2: ranks of (i,d+j), (i,d+j+1)
                                memcpy(&two, rkd + (w & 0xFFFF), 4);
                                const int keep = (j >= jmin) & ((int)(two & 0xFFFF) > rc) & ((int)(two >> 16) > rc);
                                rown[k] = (int)(S2 * k) + ft[(w >> 32) & 0xFFFF];
                                rowv[k] = (int)(w >> 48);
                                k += keep;
                            }
                            // pass 2: exact accumulation of P[n] * V_{m+1}
#if USE_IFMA
                            __m512i blo[B / 8], bhi[B / 8];   // second set of accumulators (latency)
                            for (int v = 0; v < B / 8; v++) { blo[v] = _mm512_setzero_si512(); bhi[v] = _mm512_setzero_si512(); }
                            long long q = 0;
                            for (; q + 1 < k; q += 2) {
                                const u64* Pn = P + (size_t)rown[q] * B;
                                const u64* Vn = Vblk + (size_t)rowv[q] * B;
                                const u64* Pm = P + (size_t)rown[q + 1] * B;
                                const u64* Vm = Vblk + (size_t)rowv[q + 1] * B;
                                if (q + PFD + 1 < k) {
                                    const char* pf = (const char*)(P + (size_t)rown[q + PFD] * B);
                                    const char* pg = (const char*)(P + (size_t)rown[q + PFD + 1] * B);
                                    for (int v = 0; v < B / 8; v++) { __builtin_prefetch(pf + 64 * v); __builtin_prefetch(pg + 64 * v); }
                                }
                                for (int v = 0; v < B / 8; v++) {
                                    __m512i pv = _mm512_load_si512((const void*)(Pn + 8 * v));
                                    __m512i xv = _mm512_load_si512((const void*)(Vn + 8 * v));
                                    alo[v] = _mm512_madd52lo_epu64(alo[v], pv, xv);
                                    ahi[v] = _mm512_madd52hi_epu64(ahi[v], pv, xv);
                                    __m512i pw = _mm512_load_si512((const void*)(Pm + 8 * v));
                                    __m512i xw = _mm512_load_si512((const void*)(Vm + 8 * v));
                                    blo[v] = _mm512_madd52lo_epu64(blo[v], pw, xw);
                                    bhi[v] = _mm512_madd52hi_epu64(bhi[v], pw, xw);
                                }
                            }
                            for (; q < k; q++) {
                                const u64* Pn = P + (size_t)rown[q] * B;
                                const u64* Vn = Vblk + (size_t)rowv[q] * B;
                                for (int v = 0; v < B / 8; v++) {
                                    __m512i pv = _mm512_load_si512((const void*)(Pn + 8 * v));
                                    __m512i xv = _mm512_load_si512((const void*)(Vn + 8 * v));
                                    alo[v] = _mm512_madd52lo_epu64(alo[v], pv, xv);
                                    ahi[v] = _mm512_madd52hi_epu64(ahi[v], pv, xv);
                                }
                            }
                            // total low parts stay < maxK * 2^52 <= 2^64
                            for (int v = 0; v < B / 8; v++) {
                                alo[v] = _mm512_add_epi64(alo[v], blo[v]);
                                ahi[v] = _mm512_add_epi64(ahi[v], bhi[v]);
                            }
#else
                            for (long long q = 0; q < k; q++) {
                                const u64* Pn = P + (size_t)rown[q] * B;
                                const u64* Vn = Vblk + (size_t)rowv[q] * B;
                                for (int t = 0; t < B; t++) {
                                    u128 p = (u128)Pn[t] * Vn[t];
                                    lo[t] += (u64)p & MASK52;
                                    hi[t] += (u64)(p >> 52);
                                }
                            }
#endif
#if USE_IFMA
                            for (int v = 0; v < B / 8; v++) {
                                _mm512_store_si512((void*)(lo + 8 * v), alo[v]);
                                _mm512_store_si512((void*)(hi + 8 * v), ahi[v]);
                            }
#endif
                            rs_sum += k;
                            if (k > rs_max) rs_max = k;
                            const u64* Pe = P + (size_t)S2 * k * B;
                            u64* out = Vcur + (size_t)(base[a * N + b] + kcd) * B;
                            for (int t = 0; t < B; t++) out[t] = finish(Pe[t], omdc[t], combine(lo[t], hi[t]));
                        }
                    }
                }
                nmiss += fc.misses;
            }
            rowsum[m] = rs_sum; rowmax[m] = rs_max;
            if (bs == 0)
                printf("LEVEL m=%d row entries %lld max row %lld area tables used %lld computed %lld time %.1f s\n", m, rs_sum,
                       rs_max, nft, nmiss, now() - tm);
            fflush(stdout);
            std::swap(Vnext, Vcur);
        }
        // Vnext now holds V_3. Move 2: V_2(c,d) for every label c^2 + d^2 < N^2.
        long long r2sum = 0, r2max = 0;
        #pragma omp parallel for schedule(dynamic, 1) reduction(+:r2sum) reduction(max:r2max)
        for (int cd = 0; cd < N * N; cd++) {
            int c = cd / N, d = cd % N;
            if (c * c + d * d >= N * N) continue;
            u128 tot[B];
            for (int t = 0; t < B; t++) tot[t] = 0;
            const std::vector<int>& l = pi2[c * N + d];
            const u64* Vblk = Vnext + (size_t)base[c * N + d] * B;
            long long k = 0;
            for (size_t e = 0; e < l.size(); e++) {
                long long n = (long long)S2 * k + f2[c * N + d][e];
                const u64* Pn = P + (size_t)n * B;
                const u64* Vn = Vblk + (size_t)kidx[(size_t)c * NL + l[e]] * B;
                for (int t = 0; t < B; t++) tot[t] += (u128)Pn[t] * Vn[t];
                k++;
            }
            r2sum += k;
            if (k > r2max) r2max = k;
            const u64* Pe = P + (size_t)S2 * k * B;
            for (int t = 0; t < B; t++) V2[(size_t)(c * N + d) * B + t] = finish(Pe[t], omdc[t], tot[t]);
        }
        rowsum[2] = r2sum; rowmax[2] = r2max;
        // Move 1: the fine first row, delta = 1/M.
        u128 tot[B];
        for (int t = 0; t < B; t++) tot[t] = 0;
        for (long long k = 0; k < n1; k++) {
            int i = F1list[k] / H, j = F1list[k] % H;
            int par = (i / S) * N + (j / S);
            long long n = k + f1[k];
            const u64* Pn = P + (size_t)n * B;
            const u64* Vn = V2 + (size_t)par * B;
            for (int t = 0; t < B; t++) tot[t] += (u128)Pn[t] * Vn[t];
        }
        for (int t = 0; t < nb; t++) {
            u64 W = finish(P[(size_t)n1 * B + t], omdf[t], tot[t]);
            u64 W2 = mulup51(W, W);
            u64 F = mulup51(from126(nd[t].e126), W2);
            printf("NODE %d W %llu F %llu   (W ~ %.15f, F ~ %.15f, display only)\n", nd[t].i,
                   (unsigned long long)W, (unsigned long long)F, (double)W / (double)ONE, (double)F / (double)ONE);
        }
        printf("BATCH nodes %d..%d time %.1f s (power tables %.1f s) (total %.1f s)\n", nd[0].i, nd[nb - 1].i,
               now() - tb, tp, now() - t0);
        fflush(stdout);
    }
    long long tot3 = 0, nmax = rowmax[2];
    for (int m = 3; m <= MOVES; m++) { tot3 += rowsum[m]; nmax = std::max(nmax, rowmax[m]); }
    printf("ROWS row entries moves 3..%d: %lld; move 2: %lld (max %lld); fine row: %lld\n", MOVES, tot3, rowsum[2],
           rowmax[2], n1);
    // rho = max(nmax / N^2, n1 / M) as an exact fraction
    long long rn, rd;
    if ((__int128)nmax * M >= (__int128)n1 * N * N) { rn = nmax; rd = (long long)N * N; }
    else { rn = n1; rd = M; }
    printf("SCALE %d\n", FRAC);
    printf("RHO %lld %lld   (largest coarse row %lld, fine row %lld, rho ~ %.6f)\n", rn, rd, nmax, n1, (double)rn / rd);
    printf("DONE total time %.1f s\n", now() - t0);
    return 0;
}
