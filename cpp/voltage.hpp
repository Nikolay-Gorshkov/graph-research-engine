/**
 * @file voltage.hpp
 * @brief Поиск внешнего 2-фактора с циклической симметрией слоёв.
 */
#pragma once
#include "search_start.hpp"
#include <cmath>

namespace gre::search {
/**
 * @brief Ищет цилиндр с заданным колесом и внешней степенью два.
 *
 * Из каждой вершины (a,i) ведём дугу в (a+t[i] mod w,p[i]). Перестановка p обеспечивает
 * единственную входящую дугу, ненулевые сдвиги t запрещают рёбра внутри слоя. После исключения
 * взаимно обратных дуг забываем ориентацию и получаем простой 2-фактор.
 *
 * @param[in] n Число вершин в колесе.
 * @param[in] k Степень колеса с учётом выделенного цикла.
 * @param[in] w Число слоёв, не менее трёх. Требуется nw ≤ 128.
 * @param[in] chords Хорды колеса в локальной нумерации.
 * @param[in] target Целевой диаметр, два или три.
 * @param[in] steps Лимит оценок, включая начальные состояния.
 * @param[in] seed Начальное состояние генератора.
 * @return Внешние рёбра при диаметре не выше цели. Пустой результат не доказывает невозможность.
 * @throws std::invalid_argument При неверных параметрах или хордах.
 */
inline Edges voltage(int n, int k, int w, const Edges& chords, int target, int steps, Word seed) {
    check(n >= 4 && w >= 3 && w <= 128 / n, "Требуется N ≥ 4, W ≥ 3 и NW ≤ 128");
    check(target == 2 || target == 3, "Требуется целевой диаметр 2 или 3");
    check(steps >= 0, "Отрицательное число шагов");
    const Problem problem{n, k, w, 2, 0, target};
    problem.validate();
    const Graph h = make_wheel(problem, chords);
    const int size = n * w;

    struct Row {
        Word bits[2];
        void add(int v) {
            bits[v / 64] |= bit(v);
        }
    };
    Row base[128]{};
    for (int a = 0; a < size; a += n)
        for (int i = 0; i < n; ++i) {
            base[a + i].add(a + i);
            for (int j : h.rows[i])
                base[a + i].add(a + j);
        }

    struct State {
        int p[128 / 3], t[128 / 3];
    };
    const auto score = [&](const State& x) {
        for (int i = 0; i < n; ++i) {
            const int j = x.p[i];
            if (x.p[j] == i && x.t[i] + x.t[j] == w)
                return n * size + 1;
        }
        Row closed[128];
        std::copy_n(base, size, closed);
        for (int i = 0; i < n; ++i) {
            int v = x.t[i] * n + x.p[i];
            for (int u = i; u < size; u += n) {
                closed[u].add(v);
                closed[v].add(u);
                v += n;
                if (v >= size)
                    v -= size;
            }
        }
        // Одновременный сдвиг слоёв — автоморфизм. Достаточно n источников нулевого слоя.
        int missing = 0;
        for (int i = 0; i < n; ++i) {
            Row ball = closed[i], frontier = ball;
            for (int radius = 2; radius <= target; ++radius) {
                for (int b = 0; b < 2; ++b)
                    for (Word q = frontier.bits[b]; q; q &= q - 1) {
                        const Row& row = closed[64 * b + std::countr_zero(q)];
                        ball.bits[0] |= row.bits[0];
                        ball.bits[1] |= row.bits[1];
                    }
                if (radius == 2 && target == 3)
                    for (int b = 0; b < 2; ++b)
                        frontier.bits[b] = ball.bits[b] & ~closed[i].bits[b];
            }
            missing += size - std::popcount(ball.bits[0]) - std::popcount(ball.bits[1]);
        }
        return missing;
    };

    Random rng{seed};
    constexpr int period = 8000;
    State x{};
    int current = 0;
    for (int step = 0; step < steps; ++step) {
        const int phase = step % period;
        if (!phase) {
            for (int i = 0; i < n; ++i) {
                x.p[i] = i;
                x.t[i] = 1 + rng.pick(w - 1);
                std::swap(x.p[i], x.p[rng.pick(i + 1)]);
            }
            current = score(x);
        } else {
            // Отжиг с перезапусками. Обмен сохраняет биективность, сдвиги меняются независимо.
            State y = x;
            const int u = rng.pick(n), v = rng.pick(n);
            if (rng.pick(2))
                std::swap(y.p[u], y.p[v]);
            else
                y.t[u] = 1 + rng.pick(w - 1);
            if (rng.pick(5) == 0)
                y.t[v] = 1 + rng.pick(w - 1);
            const int candidate = score(y);
            const double temp = 4.5 * std::exp(-3.2 * phase / period);
            if (candidate <= current || rng.uniform() < std::exp((current - candidate) / temp)) {
                x = y;
                current = candidate;
            }
        }
        if (!current) {
            Edges result;
            result.reserve(size);
            for (int a = 0; a < w; ++a)
                for (int i = 0; i < n; ++i)
                    result.push_back(edge(a * n + i, ((a + x.t[i]) % w) * n + x.p[i]));
            return result;
        }
    }
    return {};
}
} // namespace gre::search
