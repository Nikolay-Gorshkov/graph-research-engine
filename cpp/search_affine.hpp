/**
 * @file search_affine.hpp
 * @brief Поиск аффинных связей между двумя одинаковыми циркулянтными колёсами.
 *
 * Переход из первого слоя во второй задаётся формулой y = a * x + s по модулю n. Множитель a
 * взаимно прост с n, а различные сдвиги s задают разные паросочетания.
 */

#pragma once
#include "search_graph.hpp"

namespace gre::search {
// Координаты слоёв z=a*x и y. В них переход из первого слоя
// во второй прибавляет s, обратный вычитает s. Сдвиг обоих
// слоёв на одну и ту же величину сохраняет все расстояния.
/**
 * @brief Выполняет поиск по множествам вычетов, помещающимся в одно слово.
 *
 * В координатах a * x и y одновременный сдвиг обоих слоёв сохраняет расстояния. Поэтому для
 * проверки диаметра достаточно взять по одному источнику в каждом слое.
 */
class Cyclic {
    /// Число вершин одного слоя и модуль арифметики сдвигов.
    int n;
    /// Маска всех n допустимых вычетов.
    Word full;

    /**
     * @brief Предвычисленные множества для одного обратимого множителя по модулю n.
     */
    struct Unit {
        /// Множитель координаты первого слоя, взаимно простой с n.
        int a;
        Word inside,  ///< Замкнутая окрестность нуля в координатах первого слоя.
            both,     ///< Объединение замкнутых окрестностей нуля в обоих слоях.
            required; ///< Смещения, требующие двух межслойных переходов при пороге два.
    };

    /**
     * @brief Сдвигает множество вычетов по кругу на заданное число позиций.
     *
     * @param[in] set Исходное множество в младших n битах.
     * @param[in] k Сдвиг от нуля до n минус один.
     * @return Маска вычетов после прибавления k по модулю n.
     */
    Word rotate(Word set, int k) const {
        return ((set << k) & full) | (set >> (n - k));
    }

    /**
     * @brief Вычисляет сумму двух множеств вычетов по модулю n.
     *
     * Для каждого установленного бита меньшего по мощности множества добавляется сдвинутая копия
     * второго множества.
     *
     * @param[in] a Первое множество.
     * @param[in] b Второе множество.
     * @return Маска всех сумм элемента первого множества и элемента второго.
     */
    Word sum(Word a, Word b) const {
        if (std::popcount(a) > std::popcount(b))
            std::swap(a, b);
        Word result = 0;
        for (; a && result != full; a &= a - 1)
            result |= rotate(b, std::countr_zero(a));
        return result;
    }

    /**
     * @brief Умножает все вычеты множества на один коэффициент.
     *
     * @param[in] set Исходная маска вычетов.
     * @param[in] a Неотрицательный множитель.
     * @return Множество произведений по модулю n.
     */
    Word product(Word set, int a) const {
        Word result = 0;
        for (; set; set &= set - 1)
            result |= bit((a * std::countr_zero(set)) % n);
        return result;
    }

    /**
     * @brief Проверяет достижимость обоих слоёв из нулевой позиции каждого слоя.
     *
     * @param[in] left Замкнутая окрестность нуля в преобразованных координатах первого слоя.
     * @param[in] right Замкнутая окрестность нуля во втором слое.
     * @param[in] shifts Сдвиги при переходе во второй слой.
     * @param[in] neg Противоположные сдвиги при возвращении в первый слой.
     * @param[in] t Предельное число рёбер в пути.
     * @return Истина, если оба источника достигают всех вершин за отведённое число шагов.
     */
    bool check_roots(Word left, Word right, Word shifts, Word neg, int t) const {
        for (int root = 0; root < 2; ++root) {
            Word x = !root, y = root;
            for (int i = 0; i < t && (x & y) != full; ++i) {
                // Both layers must advance from the same round to count exactly one additional
                // edge.
                Word x1 = sum(x, left) | sum(y, neg);
                Word y1 = sum(y, right) | sum(x, shifts);
                x = x1;
                y = y1;
            }
            if ((x & y) != full)
                return false;
        }
        return true;
    }

public:
    /**
     * @brief Готовит маску допустимых вычетов для одного слоя.
     *
     * @param[in] n Порядок колеса, от 4 до 63 для аффинного поиска.
     * @pre Размер проверен вызывающей стороной.
     */
    explicit Cyclic(int n) : n(n), full(bit(n) - 1) {}

    /**
     * @brief Перебирает наборы сдвигов и взаимно простые с порядком множители.
     *
     * Каждый набор содержит нулевой сдвиг, поскольку второй слой можно перенумеровать. При пороге
     * два достаточно проверить покрытие разностями сдвигов внутри слоёв и суммами между ними. При
     * других порогах проверка выполняется из двух источников.
     *
     * @param[in] chords Хорды колеса без рёбер фиксированного цикла.
     * @param[in] l Требуемая внешняя степень от единицы до n.
     * @param[in] target Положительная верхняя граница диаметра.
     * @param[in] limit Максимальное число проверок пар из набора сдвигов и множителя.
     * @return Отсортированные внешние рёбра или пустой список, если подходящий вариант не найден в
     *     пределах бюджета.
     * @throws std::invalid_argument Если рёбра недопустимы, хорд недостаточно или колесо не
     *     является циркулянтом.
     */
    Edges find(const Edges& chords, int l, int target, Word limit) const {
        Graph h(n, chords);
        for (int i = 0; i < n; ++i)
            h.add(i, (i + 1) % n);
        check(h.rows[0].size() >= 3, "Не хватает хорд");
        for (int i = 1; i < n; ++i)
            check(h.adj[i] == rotate(h.adj[0], i), "Аффинному поиску нужен циркулянт");
        if (!limit || (target == 1 && (l < n || int(h.rows[0].size()) < n - 1)))
            return {};
        const Word right = h.adj[0] | Word{1};
        const Word right2 = sum(right, right);
        std::vector<Unit> units;
        for (int a = 1; a < n; ++a)
            if (std::gcd(a, n) == 1) {
                Word left = product(right, a);
                units.push_back({a, left, left | right, full & ~(right2 & product(right2, a))});
            }

        // Для любого непустого S сдвиг второго слоя позволяет включить 0.
        // Внутри учтены только добавки S-S. Между слоями получаем
        // S + (U ∪ aU), для обратного направления ровно его отрицание.
        for (int m = 1; m <= l; ++m) {
            std::vector<int> s(m);
            std::iota(s.begin(), s.end(), 0);
            while (true) {
                Word shifts = 0, neg = 0;
                for (int d : s) {
                    shifts |= bit(d);
                    neg |= bit((n - d) % n);
                }
                Word diff = target == 2 ? sum(shifts, neg) : 0;
                for (auto [a, left, both, required] : units) {
                    if (!limit)
                        return {};
                    --limit;
                    bool good = target == 2 ? (!(required & ~diff) && sum(shifts, both) == full)
                                            : check_roots(left, right, shifts, neg, target);
                    if (good) {
                        // Adding distinct shifts up to the requested degree cannot increase any
                        // distance.
                        for (int d = 0; int(s.size()) < l; ++d)
                            if (!(shifts & bit(d)))
                                s.push_back(d);
                        Edges out;
                        out.reserve(n * l);
                        for (int x = 0; x < n; ++x)
                            for (int d : s)
                                out.emplace_back(x, n + (a * x + d) % n);
                        std::sort(out.begin(), out.end());
                        return out;
                    }
                }
                // Advance the combination lexicographically while keeping the first shift at zero.
                int i = m - 1;
                while (i > 0 && s[i] == n - m + i)
                    --i;
                if (!i)
                    break;
                ++s[i];
                for (int j = i + 1; j < m; ++j)
                    s[j] = s[j - 1] + 1;
            }
        }
        return {};
    }
};

/**
 * @brief Проверяет размеры и запускает поиск аффинных межколёсных рёбер.
 *
 * @param[in] n Число вершин каждого из двух колёс, от 4 до 63.
 * @param[in] chords Хорды одного циркулянтного колеса в нумерации вдоль цикла.
 * @param[in] l Число внешних соседей каждой вершины, от единицы до n.
 * @param[in] target Положительная верхняя граница диаметра.
 * @param[in] limit Бюджет проверок. При нуле варианты не проверяются.
 * @return Рёбра между слоями в общей нумерации или пустой список при отсутствии результата.
 * @throws std::invalid_argument При недопустимых размерах, пороге или исходном колесе.
 */
inline Edges affine(int n, const Edges& chords, int l, int target, Word limit) {
    check(n >= 4 && n <= 63 && l >= 1 && l <= n && target > 0,
          "Аффинный поиск требует 4 ≤ N ≤ 63, 1 ≤ L ≤ N, target > 0");
    return Cyclic(n).find(chords, l, target, limit);
}
}
