// SLC_Compress.cpp : compression of a Single Lane Channel of gliders.
// Input and output: RLE files (seed + glider stream). The stream may move in ANY of the 4
// diagonal directions (NW, NE, SE, SW); the output has the same orientation (and the seed the
// same position) as the input. The program detects the direction, works on a mirrored copy
// where the stream moves NW (Life's rule is symmetric) and mirrors the result back.
//
// Usage: ./SLC_Compress input.rle output.rle [dist=61] [look=8] [mem=160]
//   dist : minimal gap allowed between two gliders (ticks)
//   look : number of gliders simulated in each test
//   mem  : memory given to the Life engine, in MB (peak RSS is about mem + 50 MB)
//
// How it works (short version):
//  1. The seed and the gliders are read from the RLE file.
//  2. A first pass replays the ORIGINAL construction once and measures, for every glider,
//     when it hits the machine. This tells how far the stream must be from the seed in the
//     internal working frame (never written to the output), and gives hints for step 3.
//  3. The main pass goes through the gliders in order. For glider k it tries every gap
//     reduction d (largest first) and keeps the first one for which the simulation with
//     the reduced gap reaches exactly the same state as the original gap, at the last
//     moment before the next glider could change anything. The contact time of glider k
//     is searched exactly, so that the simulation can be fast-forwarded to just before it;
//     every accepted candidate is re-checked without that fast-forward.
//     Speed: every long simulation uses durations aligned on multiples of 16 generations
//     (contact searches are done on a 16-generation grid then refined locally; candidates
//     are simulated for one power-of-two leap when possible), which makes hashlife about
//     three times faster here without changing any result.
//  4. The result is checked by simulating the whole original and the whole compressed
//     streams; the output is written atomically.
// A checkpoint file (<output>.ckpt) lets an interrupted run resume where it stopped.
#include "lifelib/pattern2.h"
#include <string>
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <fstream>
#include <iostream>
#include <set>
#include <map>
#include <sstream>
#include <utility>
#include <vector>

typedef long long i64;
typedef std::pair<i64, i64> Cell;                  // (x, y)
typedef apg::lifetree<uint32_t, 1> LT;

struct Gl { int ind; i64 x, y; };                  // phase (0..3) + top-left corner

static std::string base_name(const std::string& path) {
    size_t pos = path.find_last_of("/\\");
    return (pos == std::string::npos) ? path : path.substr(pos + 1);
}

// The 4 NW phases (same indices as GLIDERS in the Golly script)
static const int SH[4][5][2] = {
    {{1,0},{2,0},{0,1},{1,1},{2,2}},               // b2o$2o$2bo!
    {{0,0},{1,0},{2,0},{0,1},{1,2}},               // 3o$o$bo!
    {{1,0},{0,1},{1,1},{0,2},{2,2}},               // bo$2o$obo!
    {{0,0},{1,0},{0,1},{2,1},{0,2}}                // 2o$obo$o!
};

static i64 floordiv(i64 a, i64 b) {                // integer division "a la Python"
    i64 q = a / b;
    if ((a % b != 0) && ((a < 0) != (b < 0))) { q--; }
    return q;
}
static i64 posmod(i64 a, i64 b) {                  // modulo "a la Python"
    i64 r = a % b;
    if (r != 0 && ((r < 0) != (b < 0))) { r += b; }
    return r;
}

// Port of new_glid(): the glider advanced by 'ticks' generations (ticks < 0: moved back)
static Gl new_glid(Gl g, i64 ticks) {
    int ind0 = g.ind;
    int ind = (int) posmod(ind0 + ticks, 4);
    i64 st = (ticks > 0) ? 1 : -1;
    i64 shift = floordiv(st * ticks, 4) * st;
    i64 adj = (posmod(-st * ticks, 4) == 1) ? 1 : 0;
    i64 ph = floordiv(ind - ind % 2, 2);
    i64 dph = ph - floordiv(ind0 - ind0 % 2, 2);
    i64 ad = (dph < 0) ? -dph : dph;
    i64 dx = st * (dph * floordiv(dph - st, 2) + adj * (1 - ad));
    i64 dy = st * (dph * floordiv(dph + st, 2) + adj * (1 - ad));
    Gl r; r.ind = ind; r.x = g.x - (shift + dx); r.y = g.y - (shift + dy);
    return r;
}

static std::vector<Cell> cells_of(const Gl& g) {
    std::vector<Cell> v;
    for (int i = 0; i < 5; i++) {
        v.push_back(Cell(g.x + SH[g.ind][i][0], g.y + SH[g.ind][i][1]));
    }
    return v;
}

static bool read_rle(const std::string& fname, std::vector<Cell>& cells) {
    std::ifstream f(fname.c_str());
    if (!f) { return false; }
    std::string line, body;
    long long px = 0, py = 0;
    while (std::getline(f, line)) {
        if (line.empty()) { continue; }
        if (line[0] == '#') {
            size_t p = line.find("Pos=");
            if (line.compare(0, 6, "#CXRLE") == 0 && p != std::string::npos) {
                sscanf(line.c_str() + p + 4, "%lld,%lld", &px, &py);
            }
            continue;
        }
        if (line[0] == 'x' || line[0] == 'X') { continue; }   // header line
        body += line;
    }
    i64 x = 0, y = 0, cnt = 0;
    for (size_t i = 0; i < body.size(); i++) {
        char ch = body[i];
        if (ch >= '0' && ch <= '9') { cnt = cnt * 10 + (ch - '0'); continue; }
        if (ch == '!') { break; }
        if (ch == ' ' || ch == '\t' || ch == '\r' || ch == '\n') { continue; }
        i64 r = cnt ? cnt : 1;  cnt = 0;
        if (ch == 'b' || ch == '.') { x += r; }
        else if (ch == '$') { y += r; x = 0; }
        else if (ch == 'o') {
            for (i64 k = 0; k < r; k++) { cells.push_back(Cell(px + x + k, py + y)); }
            x += r;
        }
    }
    return true;
}

// RLE of a set of cells, translated by (-ox, -oy) (non-negative coordinates required)
static std::string cells_to_rle(std::vector<Cell> c, i64 ox, i64 oy) {
    std::vector<Cell> v;                           // sorted by y then x
    for (size_t i = 0; i < c.size(); i++) { v.push_back(Cell(c[i].second, c[i].first)); }
    std::sort(v.begin(), v.end());
    v.erase(std::unique(v.begin(), v.end()), v.end());
    std::ostringstream o;
    i64 cy = 0, cx = 0;
    size_t i = 0;
    while (i < v.size()) {
        i64 y = v[i].first - oy, x = v[i].second - ox;
        if (x < 0 || y < 0) { std::cerr << "Negative coordinates: frame bug." << std::endl; exit(4); }
        if (y > cy) { if (y - cy > 1) { o << (y - cy); } o << '$'; cy = y; cx = 0; }
        if (x > cx) { if (x - cx > 1) { o << (x - cx); } o << 'b'; cx = x; }
        size_t j = i;
        while (j + 1 < v.size() && v[j+1].first == v[i].first && v[j+1].second == v[j].second + 1) { j++; }
        i64 len = (i64)(j - i + 1);
        if (len > 1) { o << len; }
        o << 'o';
        cx = v[j].second - ox + 1;
        i = j + 1;
    }
    o << '!';
    return o.str();
}

// Splits an RLE body into lines of at most 'width' characters, never cutting a "number + letter".
static std::string wrap_rle(const std::string& body, size_t width) {
    std::string out, line;
    size_t i = 0;
    while (i < body.size()) {
        size_t j = i;
        while (j < body.size() && body[j] >= '0' && body[j] <= '9') { j++; }
        j++;                                       // the letter (b, o, $ or !)
        std::string tok = body.substr(i, j - i);
        if (!line.empty() && line.size() + tok.size() > width) { out += line + "\n"; line.clear(); }
        line += tok;
        i = j;
    }
    if (!line.empty()) { out += line + "\n"; }
    return out;
}

static apg::pattern mk(LT* lt, const std::vector<Cell>& c, i64 ox, i64 oy) {
    if (c.empty()) { return apg::pattern(lt, "", "b3s23"); }
    return apg::pattern(lt, cells_to_rle(c, ox, oy), "b3s23");
}

static bool same(apg::pattern a, apg::pattern b) {
    return (a - b).empty() && (b - a).empty();
}

// Has the glider F, present in B = A + F, already interacted with A at time t?
static bool hit(apg::pattern A, apg::pattern B, apg::pattern F, i64 t) {
    apg::pattern U = A[t];  U += F[t];
    return !same(B[t], U);
}

// First time (in generations) at which F interacts with A (B = A + F).
// The search is done on a grid of multiples of Q generations (cheaper hashlife leaps),
// bracketed around 'hint' when hint >= 0 and exponential from 0 otherwise, then refined
// inside the last Q generations by bisection from the evolved states.
// Assumes the two evolutions stay different after the contact.
// Returns -1 if there is no collision before tmax.
static i64 collision_time(apg::pattern A, apg::pattern B, apg::pattern F, i64 tmax, i64 hint) {
    const i64 Q = 16;
    i64 jmax = tmax / Q;
    i64 lo, hi;                                    // grid indices: no contact at lo*Q, contact at hi*Q
    if (hint < 0) {
        lo = 0;  hi = 1;
        while (!hit(A, B, F, hi * Q)) {
            if (hi >= jmax) { return -1; }
            lo = hi;
            hi = std::min(jmax, hi * 2);
        }
    } else {
        i64 j0 = std::min(hint, tmax) / Q;
        hi = std::min(jmax, j0 + 6);
        lo = std::max<i64>(0, j0 - 6);
        i64 step = 6;
        while (!hit(A, B, F, hi * Q)) {            // make sure 'hi' is after the contact
            if (hi >= jmax) { return -1; }
            lo = hi;
            hi = std::min(jmax, hi + step);
            step *= 2;
        }
        step = 6;
        while (lo > 0 && hit(A, B, F, lo * Q)) {   // make sure 'lo' is before the contact
            hi = lo;
            lo = std::max<i64>(0, lo - step);
            step *= 2;
        }
    }
    while (hi - lo > 1) {
        i64 mid = (lo + hi) / 2;
        if (hit(A, B, F, mid * Q)) { hi = mid; } else { lo = mid; }
    }
    // refine inside (lo*Q, hi*Q] using the evolved states at lo*Q
    apg::pattern A0 = A[lo * Q], B0 = B[lo * Q], F0 = F[lo * Q];
    i64 rlo = 0, rhi = Q;
    while (rhi - rlo > 1) {
        i64 r = (rlo + rhi) / 2;
        apg::pattern U = A0[r];  U += F0[r];
        if (!same(B0[r], U)) { rhi = r; } else { rlo = r; }
    }
    return lo * Q + rhi;
}

// ---- orientation of the stream ----
// Mirrors used: the flips of the axes (x -> -x, y -> -y, or both). They are their own inverse.
struct Orientation { int sx, sy; };                // (x, y) -> (sx * x, sy * y)
static const char* const DIRECTION_NAME[4] = { "NW", "NE", "SE", "SW" };
// Flips that turn a NW glider into a glider moving in that direction (and back).
static const int DIRECTION_FX[4] = { 1, -1, -1, 1 };
static const int DIRECTION_FY[4] = { 1, 1, -1, -1 };

static void apply_orientation(std::vector<Cell>& cells, const Orientation& o) {
    for (size_t i = 0; i < cells.size(); i++) {
        cells[i].first *= o.sx;
        cells[i].second *= o.sy;
    }
}

// Direction (0..3, see DIRECTION_NAME) of a 5-cell connected component if it has the shape
// of a glider in one of its 16 states (4 directions x 4 phases), -1 otherwise.
static int glider_direction(std::vector<Cell> comp) {
    static std::map<std::vector<Cell>, int> table;
    if (table.empty()) {
        for (int d = 0; d < 4; d++) {
            for (int p = 0; p < 4; p++) {
                std::vector<Cell> v;
                i64 mx = 0, my = 0;
                for (int i = 0; i < 5; i++) {
                    v.push_back(Cell(DIRECTION_FX[d] * SH[p][i][0], DIRECTION_FY[d] * SH[p][i][1]));
                    if (i == 0 || v.back().first < mx)  { mx = v.back().first; }
                    if (i == 0 || v.back().second < my) { my = v.back().second; }
                }
                for (size_t i = 0; i < v.size(); i++) { v[i].first -= mx; v[i].second -= my; }
                std::sort(v.begin(), v.end());
                table[v] = d;
            }
        }
    }
    if (comp.size() != 5) { return -1; }
    i64 mx = comp[0].first, my = comp[0].second;
    for (size_t i = 1; i < comp.size(); i++) {
        mx = std::min(mx, comp[i].first);
        my = std::min(my, comp[i].second);
    }
    for (size_t i = 0; i < comp.size(); i++) { comp[i].first -= mx; comp[i].second -= my; }
    std::sort(comp.begin(), comp.end());
    std::map<std::vector<Cell>, int>::const_iterator it = table.find(comp);
    return (it == table.end()) ? -1 : it->second;
}

// Finds the direction of the stream: the direction in which most gliders move (gliders
// moving in another direction are left in the seed). Returns the mirror that turns it into NW.
static Orientation detect_orientation(const std::vector<Cell>& cells) {
    std::set<Cell> alive(cells.begin(), cells.end()), seen;
    int count[4] = { 0, 0, 0, 0 };
    for (std::set<Cell>::const_iterator it = alive.begin(); it != alive.end(); ++it) {
        if (seen.count(*it)) { continue; }
        std::vector<Cell> comp, stack(1, *it);
        seen.insert(*it);
        while (!stack.empty()) {
            Cell c = stack.back(); stack.pop_back(); comp.push_back(c);
            for (int dx = -1; dx <= 1; dx++) for (int dy = -1; dy <= 1; dy++) {
                Cell nb(c.first + dx, c.second + dy);
                if (alive.count(nb) && !seen.count(nb)) { seen.insert(nb); stack.push_back(nb); }
            }
        }
        int d = glider_direction(comp);
        if (d >= 0) { count[d]++; }
    }
    int best = 0;
    for (int d = 1; d < 4; d++) { if (count[d] > count[best]) { best = d; } }
    std::cerr << "Gliders found: NW " << count[0] << ", NE " << count[1] << ", SE " << count[2]
              << ", SW " << count[3] << ". Stream direction: " << DIRECTION_NAME[best] << "." << std::endl;
    if (best != 0) {
        std::cerr << "The input is mirrored internally so that the stream moves NW; "
                     "the output is mirrored back." << std::endl;
    }
    Orientation o = { DIRECTION_FX[best], DIRECTION_FY[best] };
    return o;
}

// Splits gliders (5-cell components with one of the 4 shapes) from the seed (everything else)
static void find_gliders(const std::set<Cell>& alive, std::vector<Gl>& gl, std::vector<Cell>& seed) {
    std::vector<std::vector<Cell> > shapes(4);
    for (int p = 0; p < 4; p++) {
        for (int i = 0; i < 5; i++) { shapes[p].push_back(Cell(SH[p][i][0], SH[p][i][1])); }
        std::sort(shapes[p].begin(), shapes[p].end());
    }
    std::set<Cell> seen;
    for (std::set<Cell>::const_iterator it = alive.begin(); it != alive.end(); ++it) {
        if (seen.count(*it)) { continue; }
        std::vector<Cell> comp, stack(1, *it);
        seen.insert(*it);
        while (!stack.empty()) {
            Cell c = stack.back(); stack.pop_back(); comp.push_back(c);
            for (int dx = -1; dx <= 1; dx++) for (int dy = -1; dy <= 1; dy++) {
                Cell nb(c.first + dx, c.second + dy);
                if (alive.count(nb) && !seen.count(nb)) { seen.insert(nb); stack.push_back(nb); }
            }
        }
        int ind = -1;
        i64 mx = 0, my = 0;
        if (comp.size() == 5) {
            mx = comp[0].first; my = comp[0].second;
            for (size_t i = 1; i < comp.size(); i++) {
                mx = std::min(mx, comp[i].first); my = std::min(my, comp[i].second);
            }
            std::vector<Cell> nrm;
            for (size_t i = 0; i < comp.size(); i++) { nrm.push_back(Cell(comp[i].first - mx, comp[i].second - my)); }
            std::sort(nrm.begin(), nrm.end());
            for (int p = 0; p < 4; p++) { if (nrm == shapes[p]) { ind = p; } }
        }
        if (ind >= 0) { Gl g; g.ind = ind; g.x = mx; g.y = my; gl.push_back(g); }
        else { seed.insert(seed.end(), comp.begin(), comp.end()); }
    }
}

static bool sameGl(const Gl& a, const Gl& b) { return a.ind == b.ind && a.x == b.x && a.y == b.y; }

// ---- checkpoint file: one signature line, then "upto" and the decisions best[1..upto] ----
static void save_ckpt(const std::string& fn, const std::string& sig,
                      const std::vector<i64>& best, size_t upto) {
    std::string tmp = fn + ".tmp";
    {
        std::ofstream f(tmp.c_str());
        f << sig << "\n" << upto << "\n";
        for (size_t k = 1; k <= upto; k++) { f << best[k] << (k % 40 == 0 ? "\n" : " "); }
        f << "\n";
    }
    std::rename(tmp.c_str(), fn.c_str());
}
static bool load_ckpt(const std::string& fn, const std::string& sig,
                      std::vector<i64>& best, size_t& upto) {
    std::ifstream f(fn.c_str());
    if (!f) { return false; }
    std::string line;
    std::getline(f, line);
    if (line != sig) { return false; }
    size_t u = 0;
    if (!(f >> u)) { return false; }
    for (size_t k = 1; k <= u; k++) {
        i64 b;
        if (!(f >> b)) { return false; }
        best[k] = b;
    }
    upto = u;
    return true;
}

int main(int argc, char* argv[]) {
    if (argc < 3) {
        std::cerr << "Usage: " << argv[0]
                  << " input.rle output.rle [dist=61] [look=8] [mem=160]" << std::endl;
        return 1;
    }
    std::string inname = argv[1], outname = argv[2];
    i64 dist = (argc > 3) ? atoll(argv[3]) : 61;
    i64 look = (argc > 4) ? atoll(argv[4]) : 8;
    i64 mem  = (argc > 5) ? atoll(argv[5]) : 160;
    if (dist < 14) { dist = 14; }
    if (look < 1)  { look = 1; }
    if (mem < 32)  { mem = 32; }

    // --- 1. Reading, and separation of the seed from the gliders ---
    std::vector<Cell> cl;
    if (!read_rle(inname, cl)) { std::cerr << "Cannot read " << inname << std::endl; return 1; }
    // The stream may move in any diagonal direction: work on a copy mirrored so that it moves NW.
    const Orientation ori = detect_orientation(cl);
    apply_orientation(cl, ori);
    std::set<Cell> alive(cl.begin(), cl.end());
    std::vector<Gl> G0;
    std::vector<Cell> seed;
    find_gliders(alive, G0, seed);
    if (G0.size() < 2 || seed.empty()) {
        std::cerr << "A seed and at least 2 gliders moving in the same diagonal direction are required (found: "
                  << G0.size() << " gliders, " << seed.size() << " seed cells)." << std::endl;
        return 1;
    }
    std::sort(G0.begin(), G0.end(), [](const Gl& a, const Gl& b) { return a.x < b.x; });
    const size_t n = G0.size();

    // --- 2. Gaps, single-lane check ---
    std::vector<i64> O(n, 0), T(n, 0);
    i64 tau0 = 4 * G0[0].x - G0[0].ind;
    for (size_t j = 0; j < n; j++) {
        T[j] = (4 * G0[j].x - G0[j].ind) - tau0;
        if (!sameGl(new_glid(G0[0], -T[j]), G0[j])) {
            std::cerr << "Glider " << j << " is not on the same lane as the first one." << std::endl;
            return 1;
        }
        if (j > 0) {
            O[j] = T[j] - T[j-1];
            if (O[j] <= 0) { std::cerr << "Non-positive gap at glider " << j << std::endl; return 1; }
        }
    }

    // --- 3. Frame (all coordinates >= 0) ---
    i64 minx = seed[0].first, miny = seed[0].second;
    for (size_t i = 0; i < seed.size(); i++) { minx = std::min(minx, seed[i].first); miny = std::min(miny, seed[i].second); }
    for (size_t j = 0; j < n; j++) { minx = std::min(minx, G0[j].x); miny = std::min(miny, G0[j].y); }
    const i64 OX = minx - 64, OY = miny - 64;
    i64 smx = seed[0].first, smy = seed[0].second;
    for (size_t i = 0; i < seed.size(); i++) { smx = std::min(smx, seed[i].first); smy = std::min(smy, seed[i].second); }
    const i64 t0base = 4 * std::max<i64>(0, std::max(G0[0].x - smx, G0[0].y - smy)) + 16;

    LT lt((int) mem);
    auto M = [&](const std::vector<Cell>& c) -> apg::pattern { return mk(&lt, c, OX, OY); };

    // --- 4. Self-checks (assumptions about lifelib and new_glid) ---
    {
        std::vector<Cell> a = cells_of(Gl{0, 40, 40}), b = cells_of(Gl{0, 70, 40}), ab = a;
        ab.insert(ab.end(), b.begin(), b.end());
        apg::pattern p2 = mk(&lt, a, 0, 0);  p2 += mk(&lt, b, 0, 0);
        if (!same(mk(&lt, ab, 0, 0), p2)) {
            std::cerr << "Assumption failed: the RLE constructor normalizes the coordinates." << std::endl;
            return 2;
        }
        for (int ph = 0; ph < 4; ph++) for (i64 t = -9; t <= 9; t++) {
            Gl g0 = Gl{ph, 40, 40}, g1 = new_glid(g0, t);
            apg::pattern A = mk(&lt, cells_of(g0), 0, 0), B = mk(&lt, cells_of(g1), 0, 0);
            bool ok = (t >= 0) ? same(A[t], B) : same(A, B[-t]);
            if (!ok) { std::cerr << "Invalid new_glid port (phase " << ph << ", ticks " << t << ")." << std::endl; return 2; }
        }
    }

    // --- 5. First pass: replay the original construction, record the collision table ---
    // Gliders are added to the simulation "at the last moment": each one must be inserted
    // BEFORE the machine reaches it. In a working frame where the stream is S0 cells
    // further from the seed, X0[k] is the time (relative to the instant glider k is
    // inserted) at which glider k first touches the machine. Moving the stream by s cells
    // instead of S0 simply shifts all collisions by 4*(S0-s) ticks.
    const i64 MARGIN = 40;                         // ticks of clearance before a contact
    const i64 FASTFWD_SLACK = 120;                 // ticks (see eval)
    const i64 MINCLEAR = 100;                      // measurements below this are unreliable
    std::vector<i64> X0(n, 0);
    i64 S0 = 160, shift = 0;
    for (;; S0 *= 4) {
        if (S0 > 100000) { std::cerr << "Cannot find a working distance." << std::endl; return 2; }
        std::vector<Gl> Gs(n);
        for (size_t j = 0; j < n; j++) { Gs[j] = new_glid(G0[j], -4 * S0); }
        apg::pattern E0 = M(seed);  E0 += M(cells_of(Gs[0]));
        i64 g0 = 0, hint = -1;
        bool fail = false;
        for (size_t k = 1; k < n; k++) {
            apg::pattern gk = M(cells_of(new_glid(Gs[k], g0)));
            apg::pattern B = E0;  B += gk;
            i64 X = collision_time(E0, B, gk, 4 * S0 + (T[k] - T[k-1]) + 8000, hint);
            if (X < MINCLEAR) { fail = true; break; }
            X0[k] = X;
            if (k + 1 < n) { hint = std::max<i64>(0, X + O[k+1] - O[k]); }
            E0 += gk;
            E0 = E0[O[k]];
            g0 += O[k];
        }
        if (!fail) { break; }
    }
    {
        i64 need = 0;
        for (size_t k = 1; k < n; k++) {
            i64 dmax = std::max<i64>(0, O[k] - dist);
            i64 num = MARGIN + dmax - (X0[k] - 4 * S0);
            if (num > 0) { need = std::max(need, (num + 3) / 4); }
        }
        shift = need;
    }

    // --- 6. Main pass ---
    // The distance computed from the original timeline is a lower bound: after
    // compressions the machine may sit closer to the stream. A slack is added, and if a
    // collision still cannot be detected the distance is increased and the decisions
    // already taken are simply replayed (they do not depend on the working distance).
    shift += 40;
    std::cerr << "Working distance between seed and stream: " << shift << " cells" << std::endl;
    std::vector<Gl> Gs(n);
    std::vector<i64> Tc(n, 0);                     // original-timeline collision times (hints only)
    std::vector<i64> C(n, 0), cum(n, 0), bestv(n, 0);   // new gaps, cumulative compression, decisions
    auto setFrame = [&]() {
        for (size_t j = 0; j < n; j++) { Gs[j] = new_glid(G0[j], -4 * shift); }
        for (size_t j = 1; j < n; j++) { Tc[j] = T[j-1] + X0[j] - 4 * (S0 - shift); }
    };
    setFrame();
    i64 tot = 0, nred = 0;
    auto tstart = std::chrono::steady_clock::now();
    std::ostringstream sg;
    sg << "SLC6 n=" << n << " dist=" << dist << " look=" << look << " T=" << T[n-1]
       << " seed=" << seed.size();
    const std::string sig = sg.str();
    const std::string ckpt = outname + ".ckpt";

    // glider j, at time (tt + gg), advanced by d ticks
    auto glid = [&](size_t j, i64 d, i64 tt, i64 gg) -> apg::pattern {
        return M(cells_of(new_glid(Gs[j], tt + gg + d)));
    };

    bool needFar = false;

    // Best compression d for glider k (0 if none). Returns false if no collision could
    // be detected (the working distance is then too small).
    // The table Tc (original timeline) is only used as a starting hint for the searches:
    // after a compression the machine reacts differently, so it is not exact.
    auto eval = [&](size_t k, apg::pattern E, i64 tt, i64 gg, i64& best) -> bool {
        best = 0;
        needFar = false;
        size_t last = std::min(n - 1, k + (size_t) look - 1);
        size_t cut = last - k + 1;
        i64 dmaxk = std::max<i64>(0, O[k] - dist);
        // 1. Contact of the reference glider k with the machine (it must hit it). A glider
        //    advanced by up to dmaxk hits it about that much earlier; FASTFWD_SLACK covers
        //    the difference. Nothing touches anything before that, so E is fast-forwarded
        //    to just before. Every accepted candidate is re-checked without the
        //    fast-forward below, so this only affects speed, not correctness.
        i64 tmaxk = (T[k] - T[k-1]) + 4 * shift + 8000;
        apg::pattern g0k = glid(k, 0, tt, gg);
        apg::pattern B0 = E;  B0 += g0k;
        i64 c0 = collision_time(E, B0, g0k, tmaxk, std::max<i64>(0, Tc[k] - T[k-1]));
        if (c0 < 0) { needFar = true; return false; }
        i64 delta = std::max<i64>(0, c0 - dmaxk - FASTFWD_SLACK);
        apg::pattern Ep = (delta > 0) ? E[delta] : E;
        // 2. Reference (no compression), in the fast-forwarded frame
        apg::pattern Jprev = Ep;
        for (size_t m = k; m < last; m++) { Jprev += glid(m, delta, tt, gg); }
        apg::pattern glast = glid(last, delta, tt, gg);
        apg::pattern Jall = Jprev;  Jall += glast;
        i64 Xl = collision_time(Jprev, Jall, glast, (T[last] - T[k-1]) + 4 * shift + 8000,
                                std::max<i64>(0, Tc[last] - T[k-1] - delta));
        if (Xl < 0) { needFar = true; return false; }
        // Comparison time: the last moment at which the next glider (outside the
        // window) has not interacted yet
        i64 Xc = Xl;
        if (last + 1 < n) {
            apg::pattern gnext = glid(last + 1, delta, tt, gg);
            apg::pattern Jn = Jall;  Jn += gnext;
            i64 Xn = collision_time(Jall, Jn, gnext, (T[last + 1] - T[k-1]) + 4 * shift + 8000,
                                    std::max<i64>(0, Tc[last + 1] - T[k-1] - delta));
            if (Xn < 0) { needFar = true; return false; }
            if (Xn > Xl) { Xc = Xn - 1; }
        } else {
            Xc = Xl + 3000;                        // end of stream
        }
        apg::pattern R = Jall[Xc];
        apg::pattern R0 = Ep;
        bool haveR0 = false;
        // Align the simulated duration on a multiple of ALIGN generations (fewer hashlife
        // leaps): the gliders are simply inserted s ticks later, which is equivalent.
        const i64 ALIGN = 16;
        std::map<i64, apg::pattern> Eps;
        // Single-leap mode: every candidate is simulated for exactly H0 generations (a power
        // of two, i.e. ONE hashlife leap). The gliders are inserted at time Xc - d - H0, which
        // must be before their contact: H0 >= (Xc - contact) + slack.
        const bool single = true;
        i64 needH = (Xc - (c0 - delta)) + FASTFWD_SLACK;
        i64 H0 = 64;
        while (H0 < needH) { H0 <<= 1; }
        bool useSingle = single && (delta + Xc - dmaxk - H0 >= 0);
        apg::pattern cur = Ep;
        i64 curT = 0;
        if (useSingle) { i64 tlo = Xc - dmaxk - H0; cur = (delta + tlo > 0) ? E[delta + tlo] : E; curT = tlo; }
        for (i64 d = dmaxk; d >= 1; d--) {
            if (Xc - d < 0) { continue; }
            bool pass;
            if (useSingle) {
                i64 tau = Xc - d - H0;
                while (curT < tau) { cur = cur[1]; curT++; }
                apg::pattern W = cur;
                for (size_t i = 0; i < cut; i++) { W += glid(k + i, delta + tau + d, tt, gg); }
                pass = same(W[H0], R);
            } else {
                i64 sft = ALIGN > 1 ? posmod(Xc - d, ALIGN) : 0;
                if (Xc - d - sft < 0) { sft = 0; }
                std::map<i64, apg::pattern>::iterator ei = Eps.find(sft);
                if (ei == Eps.end()) { ei = Eps.insert(std::make_pair(sft, (delta + sft > 0) ? E[delta + sft] : E)).first; }
                apg::pattern W = ei->second;
                for (size_t i = 0; i < cut; i++) { W += glid(k + i, delta + sft + d, tt, gg); }
                pass = same(W[Xc - d - sft], R);
            }
            if (!pass) { continue; }
            if (delta > 0) {                       // re-check without fast-forward
                if (!haveR0) {
                    apg::pattern J0 = E;
                    for (size_t i = 0; i < cut; i++) { J0 += glid(k + i, 0, tt, gg); }
                    R0 = J0[Xc + delta];
                    haveR0 = true;
                }
                apg::pattern W0 = E;
                for (size_t i = 0; i < cut; i++) { W0 += glid(k + i, d, tt, gg); }
                if (!same(W0[Xc + delta - d], R0)) { continue; }
            }
            best = d;
            break;
        }
        return true;
    };

    apg::pattern E = M(seed);
    i64 gens = 0;
    // Rebuilds E (and the counters) by replaying the decisions of gliders 1..upto
    auto replay = [&](size_t upto) {
        E = M(seed);  E += M(cells_of(Gs[0]));
        gens = 0;  tot = 0;  nred = 0;  cum[0] = 0;
        for (size_t k = 1; k <= upto; k++) {
            i64 best = bestv[k];
            E += glid(k, best, tot, gens);
            tot += best;
            if (best) { nred++; }
            i64 step = O[k] - best;
            E = E[step];
            gens += step;
            C[k] = step;
            cum[k] = tot;
        }
    };

    size_t k = 1;
    {
        size_t upto = 0;
        if (load_ckpt(ckpt, sig, bestv, upto) && upto > 0 && upto < n) {
            replay(upto);
            k = upto + 1;
            std::cerr << "Resumed from checkpoint at glider " << upto << std::endl;
        } else {
            replay(0);
        }
    }
    int growths = 0;
    while (k < n) {
        i64 best = 0;
        if (!eval(k, E, tot, gens, best)) {
            if (needFar && growths < 4) {
                growths++;
                shift += std::max<i64>(60, shift / 2);
                setFrame();
                std::cerr << "Collision not detected at glider " << k
                          << ": working distance increased to " << shift << " cells" << std::endl;
                replay(k - 1);
                continue;                          // retry the same glider
            }
            best = 0;                              // last resort: no compression here
        }

        bestv[k] = best;
        E += glid(k, best, tot, gens);
        tot += best;
        if (best) { nred++; }
        i64 step = O[k] - best;
        E = E[step];
        gens += step;
        C[k] = step;
        cum[k] = tot;

        if (k % 25 == 0 || k + 1 == n) {
            double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - tstart).count();
            std::cerr << "glider " << k << "/" << (n - 1) << "  compression " << tot
                      << "  (" << s << " s)" << std::endl;
            save_ckpt(ckpt, sig, bestv, k);
        }
        k++;
    }

    // --- 7. Global check, in the frame of the output file ---
    // Output frame: the seed stays where it is in the input, the compressed glider j is
    // the input glider j advanced by its cumulative compression.
    std::vector<Cell> co = seed, cc = seed;
    for (size_t j = 0; j < n; j++) {
        std::vector<Cell> a = cells_of(G0[j]), b = cells_of(new_glid(G0[j], cum[j]));
        co.insert(co.end(), a.begin(), a.end());
        cc.insert(cc.end(), b.begin(), b.end());
    }
    i64 Tend = t0base + T[n-1] + 3000;
    bool ok = same(M(co)[Tend], M(cc)[Tend - tot]);
    std::string note;
    if (!ok) {
        // Fallback: check (and write) the stream in the working frame, i.e. moved away
        // from the seed by 'shift' cells.
        std::vector<Cell> co2 = seed, cc2 = seed;
        for (size_t j = 0; j < n; j++) {
            std::vector<Cell> a = cells_of(Gs[j]), b = cells_of(new_glid(Gs[j], cum[j]));
            co2.insert(co2.end(), a.begin(), a.end());
            cc2.insert(cc2.end(), b.begin(), b.end());
        }
        i64 Tend2 = t0base + 4 * shift + T[n-1] + 3000;
        bool ok2 = same(M(co2)[Tend2], M(cc2)[Tend2 - tot]);
        if (ok2) {
            cc = cc2;  ok = true;
            note = "WARNING: the check failed with the stream at its input distance; "
                   "the stream was written " + std::to_string(shift) + " cells further from the seed.";
            std::cerr << note << std::endl;
        }
    }
    std::cerr << (ok ? "GLOBAL CHECK: OK" : "GLOBAL CHECK: FAILED") << std::endl;

    // --- 8. Summary and output RLE (lines of at most 70 characters), written atomically ---
    i64 omin = O[1], omax = O[1], cmin = C[1], cmax = C[1];
    for (size_t j = 1; j < n; j++) {
        omin = std::min(omin, O[j]); omax = std::max(omax, O[j]);
        cmin = std::min(cmin, C[j]); cmax = std::max(cmax, C[j]);
    }
    std::ostringstream sum;
    sum << "Total compression: " << tot << " ticks, " << nred << "/" << (n - 1)
        << " gaps reduced. Min-Max gap: old " << omin << "-" << omax
        << ", new " << cmin << "-" << cmax << ". Global check: " << (ok ? "OK" : "FAILED");
    std::cerr << sum.str() << std::endl;
    {
        std::vector<Cell> outcells = cc;
        apply_orientation(outcells, ori);          // back to the orientation of the input file
        i64 ax = outcells[0].first, ay = outcells[0].second, bx = ax, by = ay;
        for (size_t i = 0; i < outcells.size(); i++) {
            ax = std::min(ax, outcells[i].first);  bx = std::max(bx, outcells[i].first);
            ay = std::min(ay, outcells[i].second); by = std::max(by, outcells[i].second);
        }
        std::string tmp = outname + ".tmp";
        {
            std::ofstream f(tmp.c_str());
            std::string binname = base_name(inname);
            std::string boutname = base_name(outname);
            f << "#C Single Lane Chanel Compression : " << binname << " --> " << boutname << "\n";
            f << "#C " << sum.str() << "\n";
            if (!note.empty()) {
                f << "#C " << note;
            }
            f << "x = " << (bx - ax + 1) << ", y = " << (by - ay + 1) << ", rule = B3/S23\n";
            f << wrap_rle(cells_to_rle(cc, ax, ay), 70);
        }
        std::rename(tmp.c_str(), outname.c_str());
    }
    if (ok) { std::remove(ckpt.c_str()); }
    return ok ? 0 : 3;
}
