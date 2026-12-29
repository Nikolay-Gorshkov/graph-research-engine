// Из корня GRE: c++ -std=c++23 -O2 research/check_rotation.cpp -o /tmp/check_rotation
// Для короткой проверки передайте программе аргумент smoke.
#ifdef NDEBUG
#error "Проверка требует включённых assert"
#endif

#include "../cpp/exact_canon.hpp"
#include <iostream>
#include <cassert>

namespace {
using namespace exact;
using namespace std;
// Все слова над алфавитом мощности q. Эталон попарно сравнивает сдвиги.
void test_words(int q, int maxn) {
    long long total = 0;
    for (int n = 1, cardinality = q; n <= maxn; n++, cardinality *= q) {
        Offsets x(n);
        for (int code = 0; code < cardinality; code++) {
            int residue = code;
            for (int i = 0; i < n; ++i) {
                x[i] = residue % q;
                residue /= q;
            }
            int winner = 0, count = 1;
            for (int i = 1; i < n; i++) {
                int k = 0;
                while (k < n && x[(i + k) % n] == x[(winner + k) % n])
                    ++k;
                if (k == n)
                    ++count;
                else if (x[(i + k) % n] < x[(winner + k) % n]) {
                    winner = i;
                    count = 1;
                }
            }
            auto [a, c] = least_rotation(x);
            assert(c == count && a == winner);
            total++;
        }
    }
    cout << "words alphabet " << q << " 1.." << maxn << ": " << total << " ok" << endl;
}
// В лексикографическом порядке первое ребро имеет самый старший бит.
// При фиксированном числе хорд максимум маски даёт минимум списка.
void subsets(int n) {
    assert(n >= 4 && n <= 8);
    Edges domain;
    int id[8][8]{};
    for (int i = 0; i < n; ++i)
        for (int j = i + 2; j < n; ++j)
            if (i || j < n - 1) {
                id[i][j] = id[j][i] = domain.size();
                domain.emplace_back(i, j);
            }
    vector<vector<unsigned>> perms;
    for (int step : {-1, 1})
        for (int start = 0; start < n; ++start) {
            vector<unsigned> bits;
            for (auto [i, j] : domain)
                bits.push_back(1u << (domain.size() - 1 -
                                      id[(start + step * i + n) % n][(start + step * j + n) % n]));
            perms.push_back(bits);
        }
    Edges x;
    for (unsigned mask = 0; mask < (1u << domain.size()); ++mask) {
        unsigned largest = 0, count = 0;
        for (auto& bits : perms) {
            unsigned bitsum = 0;
            for (unsigned m = mask; m; m &= m - 1)
                bitsum |= bits[countr_zero(m)];
            if (bitsum > largest) {
                largest = bitsum;
                count = 1;
            } else if (bitsum == largest)
                ++count;
        }
        x.clear();
        for (unsigned m = mask; m; m &= m - 1)
            x.push_back(domain[countr_zero(m)]);
        auto out = dihedral(n, x);
        unsigned got = 0;
        for (auto [i, j] : out.edges)
            got |= 1u << (domain.size() - 1 - id[i][j]);
        assert(out.stabilizer == count && got == largest && out.edges.size() == x.size() &&
               is_sorted(out.edges.begin(), out.edges.end()));
    }
    cout << "graph n=" << n << ": " << (1u << domain.size()) << " ok" << endl;
}
// На разреженных больших графах сравниваем непосредственно списки рёбер.
void direct(int n, Edges x) {
    normalize(n, 1, x);
    Edges best = x;
    U ties = 0;
    for (int step : {-1, 1})
        for (int start = 0; start < n; start++) {
            Edges image;
            for (auto [i, j] : x) {
                int a = (start + step * i + n) % n, b = (start + step * j + n) % n;
                image.emplace_back(min(a, b), max(a, b));
            }
            sort(image.begin(), image.end());
            if (image < best) {
                best = image;
                ties = 1;
            } else if (image == best)
                ++ties;
        }
    auto item = dihedral(n, x);
    assert(item.edges == best && item.stabilizer == ties);
}
} // namespace

int main(int argc, char**) {
    bool full = argc < 2;
    test_words(2, full ? 22 : 14);
    test_words(3, full ? 13 : 8);
    for (int n = 4; n <= (full ? 8 : 7); ++n)
        subsets(n);
    for (int n : {63, 64, 65, 127, 128, 255, 256, 257, 1021, 2048, 4095, 4096}) {
        direct(n, {});
        direct(n, {{0, 2}, {n - 2, 2}, {n - 1, n - 3}, {0, n - 2}});
        direct(n, {{0, 2}, {0, 3}, {0, 4}, {0, 5}, {1, 3}, {n - 2, 2}, {n - 1, n - 3}, {0, n - 2}});
        if (n % 2 == 0) {
            direct(n, {{0, n / 2}});
            Edges antipodes;
            for (int i = 0; i < n / 2; i += 16)
                antipodes.emplace_back(i, i + n / 2);
            direct(n, antipodes);
        }
    }
    cout << "sparse n<=4096 ok" << endl;
    if (full) {
        int n = 4096;
        Edges complete;
        for (int i = 0; i < n; i++)
            for (int j = i + 2; j < n; j++)
                if (i || j < n - 1)
                    complete.emplace_back(i, j);
        auto result = dihedral(n, complete);
        assert(result.edges == complete && result.stabilizer == U(2 * n));
        cout << "dense n=4096, edges=" << complete.size() << " ok" << endl;
    }
}
