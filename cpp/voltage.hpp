/**
 * @file voltage.hpp
 * @brief Поиск внешнего 2-фактора с циклической симметрией слоёв.
 */
#pragma once
#include "search_start.hpp"

namespace gre::search {
namespace voltage_detail {
using Flip = std::vector<int>;

/**
 * @brief Собирает ограниченную выборку инволюций, сохраняющих смежность H.
 *
 * Уже назначенные вершины образуют инвариантное множество. Чтобы дополнить частичную
 * инволюцию парой i ↔ j, достаточно сверить образы соседей i на этом множестве с соседями j.
 * Обратная проверка следует из инволютивности, а ребро ij отображается само в себя.
 * Остановка обхода влияет только на выбор стартов. Требуется n ≤ 42.
 */
inline std::vector<Flip> involutions(const Graph& h) {
    std::vector<Flip> result;
    Flip f(h.n);
    int nodes = 0;
    const auto visit = [&](auto&& dfs, Word free, int pairs) -> void {
        ++nodes;
        if (!free) {
            if (pairs)
                result.push_back(f);
            return;
        }
        // Сначала вершина, наиболее связанная с уже назначенными.
        int i = -1, best = -1;
        for (Word q = free; q; q &= q - 1) {
            const int v = std::countr_zero(q), degree = std::popcount(h.adj[v] & ~free);
            if (degree > best) {
                i = v;
                best = degree;
            }
        }
        Word image = 0;
        for (Word q = h.adj[i] & ~free; q; q &= q - 1)
            image |= bit(f[std::countr_zero(q)]);
        for (Word q = free; q && nodes < 2048 && result.size() < 128; q &= q - 1) {
            const int j = std::countr_zero(q);
            if ((h.adj[j] & ~free) == image) {
                f[i] = j;
                f[j] = i;
                dfs(dfs, free & ~bit(i) & ~bit(j), pairs + (i != j));
            }
        }
    };
    visit(visit, bit(h.n) - 1, 0);
    return result;
}

/**
 * @brief Выбирает индексы инволюций, для которых число орбит ближе всего к C(w−1, 2).
 *
 * На орбите инволюции пара сдвигов S_i постоянна. Если оба сдвига различны, то при числе
 * орбит больше C(w−1, 2) некоторые пары неизбежно повторяются. Меньшее число орбит
 * оставляет меньше возможностей для разных пар. Критерий выбора эвристический.
 */
inline std::vector<int> closest(const std::vector<Flip>& flips, int n, int w) {
    std::vector<int> preferred;
    const int types = (w - 1) * (w - 2) / 2;
    int best = n + types + 1;
    for (int j = 0; j < int(flips.size()); ++j) {
        int orbits = 0;
        for (int i = 0; i < n; ++i)
            orbits += i <= flips[j][i];
        const int gap = std::max(types, orbits) - std::min(types, orbits);
        if (gap < best) {
            preferred.clear();
            best = gap;
        }
        if (gap == best)
            preferred.push_back(j);
    }
    return preferred;
}
} // namespace voltage_detail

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
    if (!steps)
        return {};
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
    // Максимум n²w пропусков. Штраф ограничен 2n(k+2) единицами до умножения.
    constexpr int invalid = 1 << 20;
    const voltage_detail::Flip* flip = nullptr;
    const auto score = [&](const State& x, int weight, int limit) {
        for (int i = 0; i < n; ++i) {
            const int j = x.p[i];
            if (x.p[j] == i && x.t[i] + x.t[j] == w)
                return invalid;
        }
        // S_i — пара смещений внешних соседей i. Штрафуем повтор внутри S_i и
        // пересечения S_i ∩ S_j на рёбрах H. classes[d] хранит {i : d ∈ S_i}.
        // Эвристика поощряет разнообразие переходов и не ограничивает допустимость.
        int penalty = 0;
        if (weight) {
            Word classes[128 / 4]{};
            const auto insert = [&](int v, int offset) {
                Word& group = classes[offset];
                penalty += (group & bit(v)) ? 2 : std::popcount(group & h.adj[v]);
                group |= bit(v);
            };
            for (int i = 0; i < n; ++i) {
                insert(i, x.t[i]);
                insert(x.p[i], w - x.t[i]);
            }
            penalty *= weight;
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
            // Для pf=fp и t∘f=t отображение (a,i) ↦ (a,f(i)) — второй автоморфизм.
            // Проверяем по одному источнику на орбиту, сохраняя кратность пропусков.
            if (flip && (*flip)[i] < i)
                continue;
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
            const int count = size - std::popcount(ball.bits[0]) - std::popcount(ball.bits[1]);
            missing += flip && (*flip)[i] != i ? 2 * count : count;
            // Успех (missing == 0) важнее любого штрафа. При первом пропуске
            // частичная сумма уже даёт нижнюю оценку стоимости всего кандидата.
            if (missing && missing + penalty > limit)
                return invalid;
        }
        return missing ? missing + penalty : 0;
    };

    Random rng{seed};
    constexpr int period = 2048;
    State x{};
    int group[2][128 / 3]{}, count[2]{};
    int weight = 0, current = 0;
    std::vector<voltage_detail::Flip> flips;
    std::vector<int> preferred;
    for (int step = 0; step < steps; ++step) {
        const int phase = step % period;
        if (!phase) {
            const int round = step / period;
            // Первую попытку не задерживаем обходом группы автоморфизмов.
            if (round == 1) {
                flips = voltage_detail::involutions(h);
                preferred = voltage_detail::closest(flips, n, w);
            }
            // Чередуем симметричные и обычные перезапуски.
            flip = nullptr;
            if (!flips.empty() && round % 5) {
                const int j = round % 5 == 4 ? rng.pick(int(flips.size()))
                                             : preferred[rng.pick(int(preferred.size()))];
                flip = &flips[j];
            }
            count[0] = count[1] = 0;
            weight = target == 3 && w >= 5 && round % 4 != 3 ? 4 : 0;
            for (int i = 0; i < n; ++i) {
                x.p[i] = i;
                x.t[i] = 1 + rng.pick(w - 1);
                if (flip) {
                    const int moved = (*flip)[i] != i;
                    group[moved][count[moved]++] = i;
                    if (2 * x.t[i] == w)
                        x.t[i] = 1;
                    x.t[(*flip)[i]] = x.t[i];
                } else
                    std::swap(x.p[i], x.p[rng.pick(i + 1)]);
            }
            current = score(x, weight, invalid);
        } else {
            // При инволюции f поддерживаем pf=fp и t∘f=t. Достаточно менять образы
            // двух одинаковых по размеру орбит и синхронно обновлять сдвиги.
            State y = x;
            const int u = rng.pick(n), a = flip ? (*flip)[u] : u;
            const int v =
                flip ? group[a != u][rng.pick(count[a != u])] : (u + 1 + rng.pick(n - 1)) % n;
            const int b = flip ? (*flip)[v] : v;
            if (u != v && rng.pick(2)) {
                std::swap(y.p[u], y.p[v]);
                const bool second = a != u && a != v;
                if (second)
                    std::swap(y.p[a], y.p[b]);
                if (rng.pick(2)) {
                    std::swap(y.t[u], y.t[v]);
                    if (second)
                        std::swap(y.t[a], y.t[b]);
                }
            } else
                y.t[u] = y.t[a] = 1 + (y.t[u] + rng.pick(w - 2)) % (w - 1);
            if (rng.pick(5) == 0)
                y.t[v] = y.t[b] = 1 + rng.pick(w - 1);
            // Целочисленный отжиг: рост на d единиц принимается с вероятностью
            // (q/64)^d. Выбираем допустимый рост заранее для досрочного выхода.
            const int q = 47 - 35 * phase / period;
            int limit = current;
            while (limit < invalid && rng.pick(64) < q)
                ++limit;
            const int candidate = score(y, weight, limit);
            if (candidate <= limit) {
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
