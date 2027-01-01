// Test the single-source rank criterion on every labeled five-state binary DFA.
// Compile with g++ -std=c++17 -O3. A transformation is a base-five integer.
// A set is a 5-bit mask. "parity" pushes a binary row by XOR, whereas "image"
// computes a Boolean image by OR. The depth comparison uses both independently.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <numeric>

namespace {
constexpr int n = 5, M = 3125, masks = 1 << n, all = masks - 1;
int to[M][n], id;
std::uint16_t mul[M][M];
std::uint8_t parity[M][masks], image[M][masks], rk[M];
bool idempotent[M];

int encode(const int* a) {
    int code = 0;
    for (int i = n - 1; i >= 0; --i) code = n * code + a[i];
    return code;
}

void init() {
    for (int f = 0; f < M; ++f) {
        int v = f;
        for (int i = 0; i < n; ++i) {
            to[f][i] = v % n;
            v /= n;
        }
        for (int s = 0; s < masks; ++s) {
            for (int i = 0; i < n; ++i) {
                if ((s >> i) & 1) {
                    parity[f][s] ^= 1 << to[f][i];
                    image[f][s] |= 1 << to[f][i];
                }
            }
        }
        rk[f] = __builtin_popcount(image[f][all]);
    }
    int tmp[n];
    std::iota(tmp, tmp + n, 0);
    id = encode(tmp);
    for (int f = 0; f < M; ++f) {
        for (int h = 0; h < M; ++h) {
            for (int i = 0; i < n; ++i) tmp[i] = to[h][to[f][i]];
            mul[f][h] = encode(tmp);
        }
        idempotent[f] = mul[f][f] == f;
    }
}

// Store a basis for all augmented rows reached by each depth. The extra bit
// carries the constant one, since the source is exactly the current image.
int mindepth(int a, int b, int f) {
    const int S = image[f][all];
    int base[n + 1] = {}, rows[n + 1], length[n + 1], r = 0;
    auto add = [&](int v, int d) {
        int u = v;
        while (u) {
            int j = 31 - __builtin_clz(u);
            if (!base[j]) {
                base[j] = u;
                rows[r] = v;
                length[r++] = d;
                return;
            }
            u ^= base[j];
        }
    };
    add(masks | S, 0);
    for (int j = 0; j < r; ++j) {
        int x = rows[j] & all;
        if (parity[f][x] != S) return length[j];
        add(masks | parity[a][x], length[j] + 1);
        add(masks | parity[b][x], length[j] + 1);
    }
    return -1;
}

// Search actual subsets by breadth-first search, without any row elimination.
int direct(int a, int b, int f) {
    const int S = image[f][all];
    int queue[masks] = {S}, dist[masks] = {}, r = 1;
    std::uint32_t seen = 1u << S;
    for (int i = 0; i < r; ++i) {
        int x = queue[i];
        if (image[f][x] != S) return dist[i];
        for (int h : {a, b}) {
            int v = image[h][x];
            if (!((seen >> v) & 1)) {
                seen |= 1u << v;
                queue[r] = v;
                dist[r++] = dist[i] + 1;
            }
        }
    }
    return -1;
}
}  // namespace

int main() {
    init();
    static int stamp[M], queue[M];
    int tag = 0;
    long long hist[n + 1] = {}, checks = 0, depth[n + 2] = {}, total = 0;
    for (int a = 0; a < M; ++a) {
        for (int b = 0; b < M; ++b) {
            // Close the identity under right multiplication by one letter.
            int len = 1, rank = n;
            stamp[id] = ++tag;
            queue[0] = id;
            for (int i = 0; i < len; ++i) {
                int f = queue[i];
                rank = std::min(rank, int(rk[f]));
                for (int h : {a, b}) {
                    int x = mul[f][h];
                    if (stamp[x] != tag) {
                        stamp[x] = tag;
                        queue[len++] = x;
                    }
                }
            }
            total += len;
            ++hist[rank];
            for (int i = 0; i < len; ++i) {
                int f = queue[i];
                if (!idempotent[f] || rk[f] == 1) continue;
                int d = mindepth(a, b, f);
                if (d != direct(a, b, f) || ((d < 0) != (rank == rk[f]))) {
                    std::cerr << "mismatch " << a << " " << b << " " << f
                              << " " << d << " " << rank << "\n";
                    return 1;
                }
                ++checks;
                ++depth[d + 1];
            }
        }
    }
    std::cout << "Complete labelled five-state binary tables: " << tag << "\n";
    std::cout << "Minimum rank 1..5:";
    for (int i = 1; i <= n; ++i) std::cout << " " << hist[i];
    std::cout << "\nRealizable functions, summed over tables: " << total << "\n";
    std::cout << "Nonconstant idempotent contexts: " << checks << "\n";
    std::cout << "No violation, then shortest lengths 0..5:";
    for (auto d : depth) std::cout << " " << d;
    std::cout << "\nPASS\n";
}
