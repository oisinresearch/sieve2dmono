#include <cstdlib>
#include <cstdint>
#include <iostream>
#include <iomanip>
#include <gmpxx.h>
#include <cmath>
#include <fstream>
#include <ctime>
#include <cstring>
#include <sstream>
#include <vector>
#include <algorithm>
#include <stack>
#include <string>
#include <utility>
#include "intpoly.h"
#include "mpz_poly.h"
#include "L2lu64.h"
using namespace std;

#if defined(__SIZEOF_INT128__)
typedef unsigned __int128 uint128_t;
typedef __int128 int128_t;
#else
#error "128-bit integers are required for this NFS build."
#endif

int128_t MASK64;

// ==================== DATA STRUCTURES ====================

// 2D sieve: id = x + ((y + B2) << B1bits)
struct keyval {
    int     id;
    uint8_t logp;
};

struct SieveSide {
    int k;
    vector<int> p;
    vector<int> r;
    vector<int> n;
    vector<int> r_offset;
    uint8_t threshold;
};

// Workspace for latsieve2dmono: holds per-prime CRT tables, the
// special-q lattice basis, and the L2 scratch space.
struct SieveWorkspace {
    vector<int64_t> modpinvq;   // modinv(q, p[i])
    vector<int64_t> modqinvp;   // modinv(p[i], q)
    int64_t L[4];               // special-q lattice basis (LLL-reduced)
    int64_t qLinv[4];           // adjugate  q·L^{-1}
    L2Workspace l2ws;           // scratch space for int64L2 (always 2×2)

    explicit SieveWorkspace(int max_nump)
        : modpinvq(max_nump, 0), modqinvp(max_nump, 0), l2ws(2, 2) {}
};

// ==================== FORWARD DECLARATIONS ====================

inline int64_t gcd(int64_t a, int64_t b);
void GetlcmScalar(int B, mpz_t S, int* primes, int nump);
bool PollardPm1(mpz_ptr N, mpz_t S, mpz_t factor);
bool PollardPm1_mpz(mpz_t N, mpz_t S, mpz_t factor);
bool PollardPm1_int128(int128_t N, mpz_t S, int128_t &factor, int64_t, int64_t);
bool EECM(mpz_ptr N, mpz_t S, mpz_t factor, int d, int a, int X0, int Y0, int Z0);
bool EECM_mpz(mpz_t N, mpz_t S, mpz_t factor, int d, int a, int X0, int Y0, int Z0);
bool EECM_int128(int128_t N, mpz_t S, int128_t &factor, int d, int a, int X0, int Y0, int Z0, int64_t, int64_t);
int latsieve2dmono(int64_t skew, int64_t* f, int degfq, int degfp, int imin, int64_t q, int l,
                   int* allp, int nump, int* s, int* num_smodp,
                   keyval* M, int Mlen, int* B, bool switchab, SieveWorkspace& ws);

// ==================== MATH HELPERS ====================

inline int64_t modinv(int64_t a, int64_t m) {
    int64_t g = m, x = 0, y = 1, ta = a;
    while (ta != 0) {
        int64_t q = g / ta;
        g -= q * ta; swap(g, ta);
        x -= q * y; swap(x, y);
    }
    return (x % m + m) % m;
}

inline int64_t mod(int64_t a, int64_t m) {
    int64_t r = a % m;
    if (r < 0) r += m;
    return r;
}

inline int minnonneg(int j1, int j2) {
    if (j1 < 0 && j2 < 0) return 0;
    if (j1 < 0) return j2;
    if (j2 < 0) return j1;
    return min(j1, j2);
}

inline void mat2x2prod(const int64_t* A, const int64_t* B, int64_t* out) {
    out[0] = A[0]*B[0] + A[1]*B[2];
    out[1] = A[0]*B[1] + A[1]*B[3];
    out[2] = A[2]*B[0] + A[3]*B[2];
    out[3] = A[2]*B[1] + A[3]*B[3];
}

// ==================== I/O HELPERS ====================



void load_poly(const char* filename, mpz_t* f0_coeffs, int &deg_f0) {

	deg_f0 = 0;
    for (int i = 0; i < 20; i++) mpz_init_set_ui(f0_coeffs[i], 0);

    ifstream file(filename);
    if (!file.is_open()) {
        cerr << "Error: Could not open poly file: " << filename << endl;
        exit(1);
    }

    string line;
    while (getline(file, line)) {
        if (line.empty() || line[0] == '#') continue;
        size_t colon = line.find(':');
        if (colon == string::npos) continue;

        string key = line.substr(0, colon);
        string val_str = line.substr(colon + 1);
        val_str.erase(0, val_str.find_first_not_of(" \t"));

        // Only parsing c0, c1... for f0 side
        if (key[0] == 'c') {
            int idx = stoi(key.substr(1));
            if (idx >= 0 && idx < 20) {
                mpz_set_str(f0_coeffs[idx], val_str.c_str(), 10);
                deg_f0 = max(deg_f0, idx);
            }
        }
    }
}

void load_factor_base(const char* filename, SieveSide* sides, uint8_t* th) {
    ifstream fbfile(filename);
    if (!fbfile.is_open()) { cerr << "Error: Could not open FB file." << endl; exit(1); }
    string line;
    getline(fbfile, line); // Skip header
    for (int s = 0; s < 1; s++) {
        getline(fbfile, line);
        sides[s].k = stoi(line);
        sides[s].threshold = th[s];
        int offset = 0;
        for (int i = 0; i < sides[s].k; i++) {
            getline(fbfile, line);
            stringstream ss(line);
            string val;
            getline(ss, val, ',');
            int p = stoi(val);
            sides[s].p.push_back(p);
            int count = 0;
            while (getline(ss, val, ',')) {
                sides[s].r.push_back(stoi(val));
                count++;
            }
            sides[s].n.push_back(count);
            sides[s].r_offset.push_back(offset);
            offset += count;
        }
    }
}

// ==================== 2D LATTICE SIEVE ====================

int latsieve2dmono(int64_t skew, int64_t* f, int degfq, int degfp, int imin, int64_t q, int l,
                   int* allp, int nump, int* s, int* num_smodp,
                   keyval* M, int Mlen, int* B, bool switchab, SieveWorkspace& ws)
{
    int64_t L2[4], L3[4];

    // Grow CRT tables if this side has more primes than the workspace was built for
    if ((int)ws.modpinvq.size() < nump) {
        ws.modpinvq.resize(nump, 0);
        ws.modqinvp.resize(nump, 0);
    }

    int64_t* r = new int64_t[degfq + 1]();
    int numl = polrootsmod(f, degfq, r, q);

    int B1bits = B[0];
    int B2bits = B[1];
    int B1    = 1 << B1bits;
    int B2    = 1 << B2bits;
    int B1max = B1 - 1;
    int B2max = B2 - 1;

    // Fill CRT helpers for every factor-base prime
    for (int i = 0; i < nump; i++) {
        int64_t p = allp[i];
        if (p == q) { ws.modpinvq[i] = 0; ws.modqinvp[i] = 0; continue; }
        ws.modpinvq[i] = modinv(q, p);
        ws.modqinvp[i] = modinv(p, q);
    }

    // Build special-q lattice basis into ws.L and LLL-reduce it
    int64_t* L = ws.L;
    if (!switchab) {
        L[0] = q; L[1] = -r[l];
        L[2] = 0; L[3] = skew;
    } else {
        L[0] = q * skew; L[1] = -r[l] * skew;
        L[2] = 0;        L[3] = 1;
    }
    ws.l2ws.reset(2);
    int64L2(L, 2, 2, ws.l2ws);
    if (!switchab) { L[2] /= skew; L[3] /= skew; }
    else           { L[0] /= skew; L[1] /= skew; }

    if (numl == 0) {
        L[0] = q; L[1] = 0;
        L[2] = 0; L[3] = q;
    }

    // Compute adjugate (= q · L^{-1}) into ws.qLinv
    int64_t* qLinv = ws.qLinv;
    qLinv[0] =  L[3]; qLinv[1] = -L[1];
    qLinv[2] = -L[2]; qLinv[3] =  L[0];

    int i = imin;   // skip the very smallest primes
    int m = 0;
    cout << "# Starting sieve at prime " << allp[i] << endl;

    while (i < nump) {
        int64_t p = allp[i];
        if (p == q) { i++; continue; }

        uint8_t logp = (uint8_t)log2f((float)p);
        int64_t rl   = mod(-r[l], q);

        for (int k = 0; k < num_smodp[i]; k++) {
            int64_t n  = p * q;
            int64_t sk = mod(-(int64_t)s[i * degfp + k], p);
            int64_t t = q * ((sk * ws.modpinvq[i]) % p)
                      + p * ((rl * ws.modqinvp[i]) % q);
            if (t >= n) t -= n;

            if (!switchab) {
                L2[0] = n; L2[1] = t;
                L2[2] = 0; L2[3] = skew;
            } else {
                L2[0] = n * skew; L2[1] = t * skew;
                L2[2] = 0;        L2[3] = 1;
            }
            ws.l2ws.reset(2);
            int64L2(L2, 2, 2, ws.l2ws);
            if (!switchab) { L2[2] /= skew; L2[3] /= skew; }
            else           { L2[0] /= skew; L2[1] /= skew; }

            mat2x2prod(qLinv, L2, L3);
            for (int ii = 0; ii < 4; ii++) L3[ii] /= q;

            int u1 = (int)L3[0], u2 = (int)L3[2];
            int v1 = (int)L3[1], v2 = (int)L3[3];

            int x = 0, y = 0;
            int s1 = x, s2 = y;

            // Forward sweep
            bool inplane = true;
            while (inplane) {
                int u1B  = (u1 < 0) ? B1max : 0;
                int u2B  = (u2 < 0) ? B2max : -B2;
                int j1   = (u1 == 0) ? -1 : (x - u1B) / u1;
                int j2   = (u2 == 0) ? -1 : (y - u2B) / u2;
                int jmin = minnonneg(j1, j2);
                x -= jmin * u1; y -= jmin * u2;
                if (x >= 0 && x < B1 && y >= -B2 && y < B2) {
                    int u1Bx = (u1 < 0) ? 0 : B1max;
                    int u2Bx = (u2 < 0) ? -B2 : B2max;
                    j1   = (u1 == 0) ? -1 : (u1Bx - x) / u1;
                    j2   = (u2 == 0) ? -1 : (u2Bx - y) / u2;
                    jmin = minnonneg(j1, j2);
                    for (int j = 0; j <= jmin; j++) {
                        int id = x + ((y + B2) << B1bits);
                        M[m++] = { id, logp };
                        x += u1; y += u2;
                    }
                    x += v1; y += v2;
                } else {
                    inplane = false;
                }
            }

            // Backward sweep
            x = s1 - v1; y = s2 - v2;
            inplane = true;
            while (inplane) {
                int u1B  = (u1 < 0) ? B1max : 0;
                int u2B  = (u2 < 0) ? B2max : -B2;
                int j1   = (u1 == 0) ? -1 : (x - u1B) / u1;
                int j2   = (u2 == 0) ? -1 : (y - u2B) / u2;
                int jmin = minnonneg(j1, j2);
                x -= jmin * u1; y -= jmin * u2;
                if (x >= 0 && x < B1 && y >= -B2 && y < B2) {
                    int u1Bx = (u1 < 0) ? 0 : B1max;
                    int u2Bx = (u2 < 0) ? -B2 : B2max;
                    j1   = (u1 == 0) ? -1 : (u1Bx - x) / u1;
                    j2   = (u2 == 0) ? -1 : (u2Bx - y) / u2;
                    jmin = minnonneg(j1, j2);
                    for (int j = 0; j <= jmin; j++) {
                        int id = x + ((y + B2) << B1bits);
                        M[m++] = { id, logp };
                        x += u1; y += u2;
                    }
                    x -= v1; y -= v2;
                } else {
                    inplane = false;
                }
            }
        }

        i++;
        if (m > Mlen) {
            cout << "WARNING! m > Mlen" << endl;
            exit(1);
        }
    }

    delete[] r;
    return m;
}

// ==================== CANDIDATE COLLECTION (2D) ====================

void id2ab(int id, int B1bits, int B2, int64_t &x, int64_t &y) {
    int64_t B1 = 1LL << B1bits;
    x = (id & (B1 - 1)) - (B1 >> 1);
    y = (id >> B1bits) - B2;
}

inline bool bucket_sorter(const keyval& a, const keyval& b) { return a.id < b.id; }

void collect_candidates_2d(uint8_t threshold, keyval* M, int m_count, int64_t* L,
                            int B1bits, int B2bits, vector<int64_t>& rel_list)
{
    if (m_count <= 0) return;

    // --- 4-Pass Radix Sort (LSD) ---
    // Requires an extra buffer, but is significantly faster than std::sort
    keyval* tmp = (keyval*)malloc(m_count * sizeof(keyval));
    keyval* src = M;
    keyval* dst = tmp;

    for (int shift = 0; shift < 32; shift += 8) {
        size_t counts[256] = {0};
        for (int i = 0; i < m_count; i++) counts[(src[i].id >> shift) & 0xFF]++;
        
        size_t pos = 0;
        for (int i = 0; i < 256; i++) {
            size_t c = counts[i];
            counts[i] = pos;
            pos += c;
        }

        for (int i = 0; i < m_count; i++) {
            dst[counts[(src[i].id >> shift) & 0xFF]++] = src[i];
        }
        swap(src, dst); 
    }
    // After 4 passes and 4 swaps, 'src' points back to the original 'M' buffer
    // --- End Radix Sort ---

    int B1 = 1 << B1bits;
    int B2 = 1 << B2bits;
    int B2x2 = B2 * 2;

    uint32_t lastid = src[0].id;
    int sumlogp = src[0].logp;

    // Process grouped IDs
    for (int i = 1; i <= m_count; i++) {
        // Use i == m_count to handle the trailing logic inside one block
        if (i < m_count && src[i].id == lastid) {
            sumlogp += src[i].logp;
        } else {
            if (sumlogp > threshold) {
                int64_t x = lastid % B1;
                int64_t y = ((lastid >> B2bits) % B2x2) - B2;
                int64_t a = L[0] * x + L[1] * y;
                int64_t b = L[2] * x + L[3] * y;
                
                if (a != 0 && b != 0) {
                    if (gcd(a, (b < 0 ? -b : b)) == 1) {
                        rel_list.push_back((int64_t)lastid);
                    }
                }
            }
            if (i < m_count) {
                lastid  = src[i].id;
                sumlogp = src[i].logp;
            }
        }
    }

    free(tmp);
}

void collect_candidates_2d0(uint8_t threshold, keyval* M, int m_count, int64_t* L,
                            int B1bits, int B2bits, vector<int64_t>& rel_list)
{
	int B1 = 1 << B1bits;
	int B2 = 1 << B2bits;
	int B2x2 = B2 * 2;
    if (m_count == 0) return;
    sort(M, M + m_count, bucket_sorter);
    int lastid  = M[0].id;
    int sumlogp = M[0].logp;
    for (int i = 1; i < m_count; i++) {
        if (M[i].id == lastid) {
            sumlogp += M[i].logp;
        } else {
            if (sumlogp > threshold) {
                int64_t x = lastid % B1;
                int64_t y = ((lastid >> B2bits) % B2x2) - B2;
                int64_t a = L[0]*x+L[1]*y;
                int64_t b = L[2]*x+L[3]*y;
                int64_t g = gcd(a, b < 0 ? -b : b);
                if (a != 0 && b != 0 && g == 1)
                    rel_list.push_back((int64_t)lastid);
            }
            lastid  = M[i].id;
            sumlogp = M[i].logp;
        }
    }
    if (sumlogp > threshold) {
		int64_t x = lastid % B1;
		int64_t y = ((lastid >> B2bits) % B2x2) - B2;
		int64_t a = L[0]*x+L[1]*y;
		int64_t b = L[2]*x+L[3]*y;
        int64_t g = gcd(a, b < 0 ? -b : b);
        if (a != 0 && b != 0 && g == 1)
            rel_list.push_back((int64_t)lastid);
    }
}

// ==================== RELATIONS & COFACTORING ====================

inline int64_t gcd(int64_t a, int64_t b) {
    a = abs(a); b = abs(b);
    while (b) { int64_t t = b; b = a % b; a = t; }
    return a;
}

void trial_divide_side(mpz_t N, const vector<int>& fb_p,
                       const vector<int>& small_primes,
                       string& str, stringstream& stream) {
    if (small_primes.empty() || fb_p.empty()) return;
    int p = small_primes[0], k = 0, max_small = 1000;
    while (p < fb_p.back()) {
        while (mpz_fdiv_ui(N, p) == 0) {
            mpz_divexact_ui(N, N, p);
            if (!str.empty() && str.back() != ':' && str.back() != ',') str += ",";
            stream.str(""); stream << hex << p;
            str += stream.str();
        }
        if (p < max_small) {
            if ((size_t)(k + 1) < small_primes.size()) p = small_primes[++k];
            else p = max_small + 1;
            if (p > max_small) {
                k = 0;
                while ((size_t)k < fb_p.size() && fb_p[k] < max_small) k++;
            }
        } else {
            if ((size_t)(k + 1) < fb_p.size()) p = fb_p[++k]; else break;
        }
    }
}

bool cofactorize_side(mpz_t N, mpz_t S, const mpz_class& lpb, string& str, int BASE,
                      stack<mpz_ptr> QN, stack<int>& Q, int* algarr, mpz_t* pi,
                      mpz_t factor, mpz_t p1, mpz_t p2, mpz_t t)
{
    if (mpz_cmp_ui(N, 1) == 0) return true;
    if (mpz_probab_prime_p(N, 30)) {
        if (mpz_cmpabs(N, lpb.get_mpz_t()) > 0) return false;
        if (!str.empty() && str.back() != ':' && str.back() != ',') str += ",";
        char buf[32]; mpz_get_str(buf, BASE, N); str += buf;
        return true;
    }
    while (!Q.empty()) Q.pop(); while (!QN.empty()) QN.pop();
    QN.push(N); Q.push(2); Q.push(1); Q.push(0); Q.push(3);
    while (!QN.empty()) {
        mpz_ptr Ncur = QN.top(); QN.pop();
        int l = Q.top(); Q.pop();
        int j = 0; bool factored = false;
        while (!factored) {
            int alg = Q.top(); Q.pop(); j++;
            if      (alg == 0) factored = PollardPm1(Ncur, S, factor);
            else if (alg == 1) factored = EECM(Ncur, S, factor, 25921, 83521, 19, 9537, 2737);
            else if (alg == 2) factored = EECM(Ncur, S, factor, 1681, 707281, 3, 19642, 19803);
            if (!factored) { if (j >= l) return false; }
            else {
                mpz_set(p1, factor); mpz_divexact(p2, Ncur, factor);
                if (mpz_cmpabs(p1, p2) > 0) { mpz_set(t, p1); mpz_set(p1, p2); mpz_set(p2, t); }
                int lnext = l - j;
                for (int lt = 0; lt < lnext; lt++) algarr[lt] = Q.top(), Q.pop();
                for (int lt = 0; lt < lnext; lt++) Q.push(algarr[lnext - 1 - lt]);
                if (lnext) Q.push(lnext);
                if (mpz_probab_prime_p(p1, 30)) {
                    if (mpz_cmpabs(p1, lpb.get_mpz_t()) > 0) return false;
                    if (!str.empty() && str.back() != ':' && str.back() != ',') str += ",";
                    char buf[32]; mpz_get_str(buf, BASE, p1); str += buf;
                } else if (lnext) { mpz_set(pi[0], p1); QN.push(pi[0]); }
                else return false;
                if (mpz_probab_prime_p(p2, 30)) {
                    if (mpz_cmpabs(p2, lpb.get_mpz_t()) > 0) return false;
                    if (!str.empty() && str.back() != ':' && str.back() != ',') str += ",";
                    char buf[32]; mpz_get_str(buf, BASE, p2); str += buf;
                } else if (lnext) { mpz_set(pi[1], p2); QN.push(pi[1]); }
                else return false;
            }
        }
    }
    return true;
}

// ==================== FACTORING PRIMITIVES ====================

void GetlcmScalar(int B, mpz_t S, int* primes, int nump) {
    mpz_t* tree = new mpz_t[nump];
    mpz_t pe, pe1;
    mpz_init(pe); mpz_init(pe1);
    int n = 0, p = 2;
    while (p < B) {
        mpz_set_ui(pe, p);
        mpz_mul_ui(pe1, pe, p);
        while (mpz_cmp_ui(pe1, B) < 0) { mpz_set(pe, pe1); mpz_mul_ui(pe1, pe, p); }
        mpz_init(tree[n]); mpz_set(tree[n], pe); n++;
        p = primes[n];
    }
    mpz_clear(pe); mpz_clear(pe1);
    uint64_t treepos = n - 1;
    while (treepos > 0) {
        for (int i = 0; i <= (int)treepos; i += 2) {
            if (i < (int)treepos) mpz_lcm(tree[i/2], tree[i], tree[i+1]);
            else                  mpz_set(tree[i/2], tree[i]);
        }
        for (int i = (treepos >> 1); i < (int)treepos - 1; i++) mpz_set_ui(tree[i+1], 1);
        treepos >>= 1;
    }
    mpz_set(S, tree[0]);
    for (int i = 0; i < n; i++) mpz_clear(tree[i]);
    delete[] tree;
}

inline __int128 make_int128(uint64_t lo, uint64_t hi) {
    __int128 N = hi; N <<= 64; N += lo; return N;
}

inline __int128 gcd128(__int128 a, __int128 b) {
    a = a < 0 ? -a : a; b = b < 0 ? -b : b;
    __int128 c;
    while (b) { c = b; b = a % c; a = c; }
    return a;
}

bool PollardPm1(mpz_t N, mpz_t S, mpz_t factor) {
    int bitlen = mpz_sizeinbase(N, 2);
    if (0) {
        __int128 N128 = make_int128(mpz_getlimbn(N,0), mpz_getlimbn(N,1));
        __int128 f128 = 1;
        PollardPm1_int128(N128, S, f128, 0, 0);
        mp_limb_t* fl = mpz_limbs_modify(factor, 2);
        fl[0] = f128 & MASK64; fl[1] = f128 >> 64;
        return (f128 > 1 && f128 < N128);
    }
    return PollardPm1_mpz(N, S, factor);
}

bool PollardPm1_mpz(mpz_t N, mpz_t S, mpz_t factor) {
    int L = mpz_sizeinbase(S, 2);
    mpz_t g; mpz_init_set_ui(g, 2);
    for (int i = 2; i <= L; i++) {
        mpz_mul(g, g, g); mpz_mod(g, g, N);
        if (mpz_tstbit(S, L - i) == 1) {
            mpz_mul_2exp(g, g, 1);
            if (mpz_cmpabs(g, N) >= 0) mpz_sub(g, g, N);
        }
    }
    mpz_sub_ui(g, g, 1);
    mpz_gcd(factor, N, g);
    bool result = mpz_cmpabs_ui(factor, 1) > 0 && mpz_cmpabs(factor, N) < 0;
    mpz_clear(g);
    return result;
}

bool PollardPm1_int128(__int128 N, mpz_t S, __int128 &factor, int64_t, int64_t) {
    int L = mpz_sizeinbase(S, 2);
    __int128 g = 2;
    for (int i = 2; i <= L; i++) {
        g = g * g % N;
        if (mpz_tstbit(S, L - i) == 1) { g = g * 2; if (g >= N) g -= N; }
    }
    g -= 1;
    factor = gcd128(N, g);
    return (factor > 1 && factor < N);
}

bool EECM(mpz_t N, mpz_t S, mpz_t factor, int d, int a, int X0, int Y0, int Z0) {
    int bitlen = mpz_sizeinbase(N, 2);
    if (0) {
        __int128 N128 = make_int128(mpz_getlimbn(N,0), mpz_getlimbn(N,1));
        __int128 f128 = 1;
        EECM_int128(N128, S, f128, d, a, X0, Y0, Z0, 0, 0);
        mp_limb_t* fl = mpz_limbs_modify(factor, 2);
        fl[0] = f128 & MASK64; fl[1] = f128 >> 64;
        return (f128 > 1 && f128 < N128);
    }
    return EECM_mpz(N, S, factor, d, a, X0, Y0, Z0);
}

bool EECM_mpz(mpz_t N, mpz_t S, mpz_t factor, int d, int a, int X0, int Y0, int Z0) {
    mpz_t SX, SY, SZ, A, B, B2, B3, C, dC, B2mC, D, CaD, B2mCmD, E, EmD, F, AF, G, AG;
    mpz_t aC, DmaC, H, Hx2, J, X0aY0xB, X0aY0xB_mCmD, X, Y, Z, mulmod;
    mpz_init_set_ui(SX, X0); mpz_init_set_ui(SY, Y0); mpz_init_set_ui(SZ, Z0);
    mpz_init(A); mpz_init(B); mpz_init(B2); mpz_init(B3); mpz_init(C); mpz_init(dC);
    mpz_init(B2mC); mpz_init(D); mpz_init(CaD); mpz_init(B2mCmD); mpz_init(E);
    mpz_init(EmD); mpz_init(F); mpz_init(AF); mpz_init(G); mpz_init(AG); mpz_init(aC);
    mpz_init(DmaC); mpz_init(H); mpz_init(Hx2); mpz_init(J);
    mpz_init(X0aY0xB); mpz_init(X0aY0xB_mCmD); mpz_init(X); mpz_init(Y); mpz_init(Z);
    mpz_init(mulmod);
    int L = mpz_sizeinbase(S, 2);
    for (int i = 2; i <= L; i++) {
        mpz_add(B, SX, SY);
        mpz_mul(mulmod, B, B);      mpz_mod(B2, mulmod, N);
        mpz_mul(mulmod, SX, SX);    mpz_mod(C, mulmod, N);
        mpz_mul(mulmod, SY, SY);    mpz_mod(D, mulmod, N);
        mpz_mul_ui(E, C, a);
        mpz_add(F, E, D);
        mpz_mul(mulmod, SZ, SZ);    mpz_mod(H, mulmod, N);
        mpz_mul_2exp(Hx2, H, 1);
        mpz_sub(J, F, Hx2);
        mpz_add(CaD, C, D);
        mpz_sub(B2mCmD, B2, CaD);
        mpz_mul(X, B2mCmD, J);
        mpz_sub(EmD, E, D);
        mpz_mul(Y, F, EmD);
        mpz_mul(Z, F, J);
        mpz_mod(SX, X, N); mpz_mod(SY, Y, N); mpz_mod(SZ, Z, N);
        if (mpz_tstbit(S, L - i) == 1) {
            mpz_mul_ui(A, SZ, Z0);
            mpz_add(B, SX, SY);
            mpz_mul(mulmod, A, A);            mpz_mod(B3, mulmod, N);
            mpz_mul_ui(C, SX, X0);
            mpz_mul_ui(D, SY, Y0);
            mpz_mul_ui(dC, C, d);
            mpz_add(CaD, C, D);
            mpz_mul(mulmod, dC, D);           mpz_mod(E, mulmod, N);
            mpz_sub(F, B3, E);
            mpz_add(G, B3, E);
            mpz_mul_ui(mulmod, B, X0 + Y0);   mpz_mod(X0aY0xB, mulmod, N);
            mpz_sub(X0aY0xB_mCmD, X0aY0xB, CaD);
            mpz_mul(mulmod, A, F);            mpz_mod(AF, mulmod, N);
            mpz_mul(X, AF, X0aY0xB_mCmD);
            mpz_mul(mulmod, A, G);            mpz_mod(AG, mulmod, N);
            mpz_mul_ui(aC, C, a);
            mpz_sub(DmaC, D, aC);
            mpz_mul(Y, AG, DmaC);
            mpz_mul(Z, F, G);
            mpz_mod(SX, X, N); mpz_mod(SY, Y, N); mpz_mod(SZ, Z, N);
        }
    }
    mpz_gcd(factor, N, SX);
    mpz_clear(mulmod); mpz_clear(SZ); mpz_clear(SY); mpz_clear(SX);
    mpz_clear(A); mpz_clear(B); mpz_clear(B2); mpz_clear(B3); mpz_clear(C); mpz_clear(dC);
    mpz_clear(B2mC); mpz_clear(D); mpz_clear(CaD); mpz_clear(B2mCmD); mpz_clear(E);
    mpz_clear(EmD); mpz_clear(F); mpz_clear(AF); mpz_clear(G); mpz_clear(AG); mpz_clear(aC);
    mpz_clear(DmaC); mpz_clear(H); mpz_clear(Hx2); mpz_clear(J);
    mpz_clear(X0aY0xB); mpz_clear(X0aY0xB_mCmD); mpz_clear(X); mpz_clear(Y); mpz_clear(Z);
    return mpz_cmpabs_ui(factor, 1) > 0 && mpz_cmpabs(factor, N) < 0;
}

bool EECM_int128(__int128 N, mpz_t S, __int128 &factor,
                 int d, int a, int X0, int Y0, int Z0, int64_t, int64_t) {
    __int128 SX = X0, SY = Y0, SZ = Z0;
    __int128 A, B, B2, B3, C, dC, D, CaD, E, F, AF, G, AG;
    __int128 aC, DmaC, H, Hx2, J, X0aY0xB, X0aY0xB_mCmD, X, Y, Z;
    int L = mpz_sizeinbase(S, 2);
    for (int i = 2; i <= L; i++) {
        B = SX + SY; B2 = (B * B) % N;
        C = (SX * SX) % N; D = (SY * SY) % N;
        __int128 E2 = C * a; __int128 F2 = E2 + D;
        H = (SZ * SZ) % N; Hx2 = H << 1; J = F2 - Hx2;
        CaD = C + D;
        X = (B2 - CaD) * J; Y = F2 * (E2 - D); Z = F2 * J;
        SX = X % N; SY = Y % N; SZ = Z % N;
        if (mpz_tstbit(S, L - i) == 1) {
            A = SZ * Z0; B = SX + SY;
            B3 = (A * A) % N;
            C = SX * X0; D = SY * Y0; dC = C * d; CaD = C + D;
            E = (dC * D) % N; F = B3 - E; G = B3 + E;
            X0aY0xB = (B * (X0 + Y0)) % N;
            X0aY0xB_mCmD = X0aY0xB - CaD;
            AF = (A * F) % N; X = AF * X0aY0xB_mCmD;
            AG = (A * G) % N; aC = C * a; DmaC = D - aC;
            Y = AG * DmaC; Z = F * G;
            SX = X % N; SY = Y % N; SZ = Z % N;
        }
    }
    factor = gcd128(N, SX);
    return (factor > 1 && factor < N);
}

// ==================== MAIN ====================

int main(int argc, char** argv)
{
    MASK64 = ((int128_t)1 << 64) - 1;

    // Usage: ./sievemono2d inputpoly fb q_min q_max lpb th0 cofbits Abits Bbits switchab
    if (argc != 12) {
        cerr << "Usage: ./sievemono2d inputpoly fb imin q_min q_max lpb th0 cofbits "
            "Abits Bbits switchab" << endl;
        return 1;
    }

    // 1. Configuration
    int imin = atoi(argv[3]);
    int64_t q_min    = atoll(argv[4]);
    int64_t q_max    = atoll(argv[5]);
    mpz_t qmpz; mpz_init(qmpz);
    mpz_class lpb(argv[6]);
    uint8_t th[1]   = { (uint8_t)atoi(argv[7]) };
    int     cofbits  = atoi(argv[8]);
    int     ABbits[2] = { atoi(argv[9]), atoi(argv[10]) };
    bool    switchab = atoi(argv[11]) != 0;

    int B1   = 1 << ABbits[0];
    int B2   = 1 << ABbits[1];
    int B2x2 = B2 * 2;
    int Mlen = B1 * 2l * B2;

    // 2. Load polynomials
    double skew = 1.0; int degf0;
    mpz_t f0coeffs[20];
    load_poly(argv[1], f0coeffs, degf0);
    mpz_poly f0; mpz_poly_init(f0, degf0);
    mpz_poly_set_mpz(f0, f0coeffs, degf0);

    // 3. Load factor base
    SieveSide sides[1];
    load_factor_base(argv[2], sides, th);

    // 4. Prime sieve
    vector<int> small_primes;
    {
        int maxs = 1 << 21; vector<char> sv(maxs + 1, 0);
        for (int i = 2; (int64_t)i * i <= maxs; i++)
            if (!sv[i]) for (int j = i * i; j <= maxs; j += i) sv[j] = 1;
        for (int i = 2; i <= maxs; i++) if (!sv[i]) small_primes.push_back(i);
    }

    // Build flat root arrays from the factor-base r arrays
    int nump0 = sides[0].k;
    vector<int> s0(nump0 * degf0, 0), num_smodp0(nump0, 0);
    for (int i = 0; i < nump0; i++) {
        num_smodp0[i] = sides[0].n[i];
        for (int k = 0; k < sides[0].n[i]; k++)
            s0[i * degf0 + k] = sides[0].r[sides[0].r_offset[i] + k];
    }
    vector<int> allp0(nump0);
    for (int i = 0; i < nump0; i++) allp0[i] = sides[0].p[i];

    // 5. Allocate sieve buffer and workspace (one allocation for the whole run)
    vector<keyval> M(Mlen);
    SieveWorkspace ws(nump0);

    // 6. Cofactorization setup
    mpz_t N0, N1, S, factor, p1, p2, t, g1, A, B, pi[8];
    mpz_t r0; mpz_init(r0);
    mpz_init(N0); mpz_init(N1); mpz_init(S); mpz_init(factor);
    mpz_init(p1); mpz_init(p2); mpz_init(t); mpz_init(g1);
    mpz_init(A);  mpz_init(B);
    for (int i = 0; i < 8; i++) mpz_init(pi[i]);
    GetlcmScalar(1 << cofbits, S, small_primes.data(), (int)small_primes.size());
    mpz_poly i1; mpz_poly_init(i1, 3);
    vector<int64_t> rel0;
    double t0 = 0;

    // 7. Main loop: iterate over special-q primes in [q_min, q_max]
    int64_t q = q_min;
    while (q < q_max) {
        mpz_set_ui(qmpz, q);
        mpz_nextprime(qmpz, qmpz);
        q = mpz_get_ui(qmpz);
        // Only use q values that have a root on the algebraic side
        vector<int64_t> rq(degf0 + 1);
        int64_t f0modq[20];
        for (int i = 0; i <= degf0; i++) f0modq[i] = mpz_mod_ui(r0, f0coeffs[i], q);
        int numl = polrootsmod(f0modq, degf0, rq.data(), q);
        if (numl == 0) continue;

        for (int l = 0; l < numl; l++) {
            cout << "# Special-q = " << q << ", root = " << rq[l] << endl;

            // compute special-q lattice L
            int64_t L[4];
            if (!switchab) {
                L[0] = q; L[1] = -rq[l];
                L[2] = 0; L[3] = skew;
            }
            else {
                L[0] = q*skew; L[1] = -rq[l]*skew;
                L[2] = 0; L[3] = 1;
            }
            int64L2(L, 2, 2, ws.l2ws);  // LLL reduce L, time log(q)^2
            if (!switchab) {
                L[2] /= skew; L[3] /= skew;
            }
            else {
                L[0] /= skew; L[1] /= skew;
            }

            rel0.clear();

            // Side 0
            cout << "# Starting sieve on side 0..." << endl;
            clock_t start = clock();
            int m0 = latsieve2dmono((int64_t)skew, f0modq, degf0, degf0, imin, q, l,
                                    allp0.data(), nump0, s0.data(), num_smodp0.data(),
                                    M.data(), Mlen, ABbits, switchab, ws);
            double t0 = (clock() - start) / (double)CLOCKS_PER_SEC;
            cout << "# Finished! Time taken: " << t0 << "s" << endl;
            cout << "# Size of lattice point list is " << m0 << "." << endl;
            start = clock();
            collect_candidates_2d(sides[0].threshold, M.data(), m0, L, ABbits[0], ABbits[1], rel0);
            t0 = (clock() - start) / (double)CLOCKS_PER_SEC;
            cout << "# " << rel0.size() << " candidates on side 0 (sort: " << t0 << "s)" << endl;

            // print list of potential relations
            int R = 0;
            for (int i = 0; i < (int)(rel0.size()-1); i++)
            {
                if (rel0[i] != 0) {
                    int64_t x = rel0[i] % B1;
                    int64_t y = ((rel0[i] >> ABbits[1]) % B2x2) - B2;
                    if (x != 0 || y != 0) {
                        /*if (R < 7) {
                            // compute [a,b]
                            int64_t a = L[0]*x+L[1]*y;
                            int64_t b = L[2]*x+L[3]*y;
                            cout << "#debug: " << rel0[i] << ": " << a << "," << b << ", x=" << x
                                << ",y=" << y << endl;
                        }*/
                        R++;
                    }
                }
            }
            cout << "# " << R << " potential relations found." << endl;

            // Cofactorization
            cout << "# Starting cofactorization..." << endl;
            start = clock();
            R = 0;
            stringstream stream;
            for (int64_t rel_id : rel0) {
                int64_t x = rel_id % B1;
                int64_t y = ((rel_id >> ABbits[1]) % B2x2) - B2;
                int64_t a = L[0] * x + L[1] * y;
                int64_t b = L[2] * x + L[3] * y;
                mpz_set_si(A, a); mpz_set_si(B, b);
                mpz_gcd(g1, A, B);
                mpz_divexact(A, A, g1); mpz_divexact(B, B, g1);
                mpz_poly_setcoeff(i1, 0, A); mpz_poly_setcoeff(i1, 1, B);
                mpz_poly_resultant(N0, f0, i1);
                mpz_abs(N0, N0);
                string str = string(mpz_get_str(NULL, 10, A)) + "," +
                             string(mpz_get_str(NULL, 10, B)) + ":";
                stack<mpz_ptr> QN; stack<int> Q; int algarr[3];
                trial_divide_side(N0, sides[0].p, small_primes, str, stream);
                if (cofactorize_side(N0, S, lpb, str, 16, QN, Q, algarr, pi, factor, p1, p2, t)) {
                    R++;
                    cout << str << endl;
                }
            }
            t0 = (clock() - start) / (double)CLOCKS_PER_SEC;
            cout << "# Cofactorization: " << t0 << "s, " << R << " relations found." << endl;
        }
    }

    // 8. Cleanup
    mpz_poly_clear(f0); mpz_poly_clear(i1);
    mpz_clear(N0); mpz_clear(N1); mpz_clear(S); mpz_clear(factor); mpz_clear(r0);
    mpz_clear(p1); mpz_clear(p2); mpz_clear(t); mpz_clear(g1);
    mpz_clear(A); mpz_clear(B); mpz_clear(qmpz);
    for (int i = 0; i < 20; i++) mpz_clear(f0coeffs[i]);
    for (int i = 0; i < 8; i++) mpz_clear(pi[i]);
    return 0;
}

