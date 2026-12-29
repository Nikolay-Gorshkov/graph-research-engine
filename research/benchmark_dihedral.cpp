/**
 * @file benchmark_dihedral.cpp
 * @brief Сверка всех множеств хорд до N=8 с e8807e4 и замер двух функций dihedral.
 *
 * Сборка со снабжённым именем baseline_canon.hpp файлом из e8807e4 описана
 * в docs/dihedral.md. Нормализация входа выполняется вне замеров.
 */
#include <chrono>
#include <cstdio>
#include <random>
#define exact oldexact
#include "baseline_canon.hpp"
#undef exact
#include "../cpp/exact_canon.hpp"

namespace {
int counter = 0;
using Clock = std::chrono::steady_clock;

void check(int n, const exact::Edges& edges) {
    ++counter;
    auto old = oldexact::dihedral(n, edges);
    auto cur = exact::dihedral(n, edges);
    if (old.edges != cur.edges || old.stabilizer != cur.stabilizer)
        throw std::logic_error("Расхождение канонизации");
}

void bench(const char* type, int n, const exact::Edges& edges, int repeats) {
    unsigned checksum = 0;
    auto measure = [&](auto fn) {
        auto start = Clock::now();
        for (int i = 0; i < repeats; ++i) {
            auto result = fn(n, edges);
            checksum += unsigned(result.stabilizer + result.edges.size());
        }
        return std::chrono::duration<double, std::micro>(Clock::now() - start).count() / repeats;
    };
    std::array<double, 5> old{}, current{};
    for (int k = 0; k < 5; ++k) {
        if (k % 2) {
            current[k] = measure(exact::dihedral);
            old[k] = measure(oldexact::dihedral);
        } else {
            old[k] = measure(oldexact::dihedral);
            current[k] = measure(exact::dihedral);
        }
    }
    std::sort(old.begin(), old.end());
    std::sort(current.begin(), current.end());
    std::printf("%s n=%d m=%zu repetitions=%d old_us=%.3f new_us=%.3f checksum=%u\n", type, n,
                edges.size(), repeats, old[2], current[2], checksum);
}
} // namespace

int main() {
    for (int n = 4; n <= 8; ++n) {
        exact::Edges all;
        for (int i = 0; i < n; ++i)
            for (int j = i + 2; j < n; ++j)
                if (j - i != n - 1)
                    all.emplace_back(i, j);
        for (unsigned mask = 0; mask < (1u << all.size()); ++mask) {
            exact::Edges edges;
            for (int i = 0; i < int(all.size()); ++i)
                if ((mask >> i) & 1)
                    edges.push_back(all[i]);
            check(n, edges);
        }
    }
    std::mt19937 gen(20261229);
    for (int t = 0; t < 10000; ++t) {
        int n = 9 + gen() % 92;
        exact::Edges edges;
        unsigned threshold = gen() % 100;
        for (int i = 0; i < n; ++i)
            for (int j = i + 2; j < n; ++j)
                if (j - i != n - 1 && gen() % 100 < threshold)
                    edges.emplace_back(i, j);
        check(n, edges);
    }
    std::printf("PASS %d\n", counter);
    for (int n : {16, 64, 256, 1024, 4096}) {
        exact::Edges edges;
        for (int i = 0; i < n / 2; ++i)
            edges.emplace_back(i, i + n / 2);
        bench("opposite", n, edges, std::max(2, 2000000 / (n * n)));
        std::shuffle(edges.begin(), edges.end(), gen);
        edges.resize(n / 4);
        std::sort(edges.begin(), edges.end());
        bench("partial", n, edges, 100000 / n);
        if (n > 1024)
            continue;
        edges.clear();
        for (int i = 0; i < n; ++i)
            for (int j = i + 2; j < n; ++j)
                if (j - i != n - 1 && gen() % 2)
                    edges.emplace_back(i, j);
        bench("dense", n, edges, std::max(2, 500000 / (n * n)));
    }
}
