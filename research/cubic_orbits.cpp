/**
 * @file cubic_orbits.cpp
 * @brief Автономный поиск периодических паросочетаний для диаметров пять и шесть.
 *
 * Нулевой штраф даёт явный пример. Положительный штраф по исчерпании бюджета
 * не позволяет утверждать невозможность заданного диаметра. См. docs/wheel36.md.
 */
#include <array>
#include <bitset>
#include <cmath>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string_view>
#include <utility>

namespace {
constexpr int limit = 110;
using Set = std::bitset<limit>;

/// Параметры одного опыта. Период делит порядок с чётным частным.
struct Trial {
    int n, period, restarts;
    unsigned seed;
    double initial, cooling;
    int diameter = 5, steps = 80000;
};

/**
 * @brief Ищет колесо, инвариантное при сдвиге на period позиций.
 * @param[in] trial Порядок, период, бюджет и расписание охлаждения.
 */
void run(Trial trial) {
    auto [n, p, restarts, seed, initial, cooling, diameter, steps] = trial;
    if (p <= 0 || n < 6 || n > limit || n % (2 * p))
        throw std::invalid_argument("Недопустимый порядок или период");
    std::mt19937 rng(seed);
    std::array<int, limit> mate{}, winner{};
    std::array<Set, limit> near{}, ball{}, three{};
    int best = n * n;
    long long calls = 0;
    auto opposite = [&](int i) { return (i + n / 2) % n; };
    auto pair = [&](int x, int y) {
        for (int i = 0; i < n; i += p) {
            mate[(x + i) % n] = (y + i) % n;
            mate[(y + i) % n] = (x + i) % n;
        }
    };
    // Расстояние не превосходит d тогда и только тогда, когда пересекаются
    // шары радиусов 3 и d−3. Достаточно по одному источнику от каждой орбиты.
    auto score = [&](int stop) {
        ++calls;
        for (int i = 0; i < n; ++i)
            near[i].reset().set(i).set(mate[i]).set((i + 1) % n).set((i + n - 1) % n);
        for (int i = 0; i < n; ++i)
            ball[i] = near[mate[i]] | near[(i + 1) % n] | near[(i + n - 1) % n];
        for (int i = 0; i < (diameter == 6 ? n : p); ++i)
            three[i] = ball[mate[i]] | ball[(i + 1) % n] | ball[(i + n - 1) % n];
        const auto& target = diameter == 6 ? three : ball;
        int q = 0;
        for (int i = 0; i < p; ++i) {
            for (int j = 0; j < n; ++j)
                if ((three[i] & target[j]).none() && ++q >= stop)
                    return stop;
        }
        if (q < best) {
            best = q;
            winner = mate;
        }
        return q;
    };
    for (int run = 0; run < restarts && best; ++run) {
        for (int i = 0; i < p; ++i)
            pair(i, opposite(i));
        int q = score(n * n);
        for (int step = 0; step < steps && best; ++step) {
            int i = rng() % p, j = rng() % n;
            int x = mate[i], y = mate[j];
            auto adjacent = [&](int a, int b) {
                return std::abs(a - b) == 1 || std::abs(a - b) == n - 1;
            };
            if (i % p == j % p || i % p == y % p || adjacent(i, j) || adjacent(x, y))
                continue;
            // Две орбиты заменяются целиком. Если одна самосопряжённая,
            // оставшийся класс вершин спаривается по антиподам.
            pair(i, j);
            if (x == opposite(i)) {
                if (y != opposite(j))
                    pair(y, opposite(y));
            } else if (y == opposite(j))
                pair(x, opposite(x));
            else
                pair(x, y);
            double temperature = initial - cooling * step / steps;
            double u = (1. + rng()) / (1. + rng.max());
            int stop = q + 1 - int(std::log(u) * temperature);
            int next = score(stop);
            if (next >= stop) {
                pair(i, x);
                pair(j, y);
            } else
                q = next;
        }
    }
    std::cout << "N=" << n << " p=" << p << " calls=" << calls << " q=" << best << " LCF=";
    for (int i = 0; i < p; ++i)
        std::cout << ' ' << (winner[i] - i + n) % n;
    std::cout << std::endl;
}
} // namespace

int main(int argc, char** argv) {
    if (argc == 2 && std::string_view(argv[1]) == "--six") {
        for (auto [n, p] : std::array<std::pair<int, int>, 7>{
                 {{96, 6}, {98, 7}, {100, 5}, {102, 17}, {104, 13}, {108, 18}, {110, 11}}})
            run({n, p, 300, 2027, 3.7, 3.6, 6, 40000});
        return 0;
    }
    run({58, 29, 100, 2026, 2.8, 2.7});
    run({62, 31, 1500, 2027, 2.8, 2.7});
    run({64, 16, 300, 2027, 2.3, 2.2});
    if (argc == 2 && std::string_view(argv[1]) == "--full") {
        run({66, 11, 300, 2027, 2.3, 2.2});
        run({68, 17, 300, 2027, 2.3, 2.2});
    }
}
