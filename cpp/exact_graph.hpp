/**
 * @file exact_graph.hpp
 * @brief Описывает граф для точного поиска и вычисляет границы его диаметра.
 *
 * Каждой вершине отвечает один бит. Вершины одного колеса занимают непрерывный диапазон
 * индексов. Это представление используют и поиск в глубину, и отдельный подсчёт орбит.
 */

#pragma once
#include "exact_canon.hpp"

namespace exact {
/// @brief Маски смежности по индексам исходных вершин для графа порядка до 64.
using Rows = std::array<U, 64>;

/**
 * @brief Строит маску одной вершины.
 * @param[in] v Индекс вершины от 0 до 63.
 * @return Маска с единственным установленным битом в позиции @p v.
 */
inline U bit(int v) {
    return U{1} << v;
}

/**
 * @brief Выделяет младшие биты без сдвига на полную ширину слова.
 * @param[in] size Число устанавливаемых битов от 0 до 64.
 * @return Маска вершин с индексами из полуинтервала `[0, size)`.
 */
inline U low(int size) {
    return size == 64 ? ~U{} : bit(size) - 1;
}

/**
 * @brief Находит младший установленный бит, сохраняя маску.
 * @param[in] set Множество вершин.
 * @return Наименьший индекс в множестве или 64 для пустого множества.
 */
inline int first(U set) {
    return std::countr_zero(set);
}

/**
 * @brief Извлекает вершину с наименьшим индексом и снимает соответствующий бит.
 * @param[in,out] set Маска оставшихся вершин.
 * @pre Маска непуста.
 * @return Индекс извлечённой вершины.
 */
inline int pop(U& set) {
    int v = first(set);
    set &= set - 1;
    return v;
}

/**
 * @brief Устанавливает оба бита смежности для неориентированного ребра.
 * @param[in,out] a Маски смежности.
 * @param[in] u Индекс первого конца в диапазоне `[0, 64)`.
 * @param[in] v Индекс второго конца в диапазоне `[0, 64)`.
 */
inline void join(Rows& a, int u, int v) {
    a[u] |= bit(v);
    a[v] |= bit(u);
}

/**
 * @brief Снимает оба бита смежности для неориентированного ребра.
 * @param[in,out] a Маски смежности.
 * @param[in] u Индекс первого конца в диапазоне `[0, 64)`.
 * @param[in] v Индекс второго конца в диапазоне `[0, 64)`.
 */
inline void erase(Rows& a, int u, int v) {
    a[u] &= ~bit(v);
    a[v] &= ~bit(u);
}

/**
 * @brief Находит все вершины, достижимые за один шаг из заданного множества.
 * @param[in] a Маски смежности.
 * @param[in] mask Начальные вершины.
 * @return Объединение выбранных строк, которое может включать и начальные вершины.
 */
inline U neighbors(const Rows& a, U mask) {
    U result = 0;
    while (mask)
        result |= a[pop(mask)];
    return result;
}

/**
 * @brief Извлекает рёбра из верхнего треугольника матрицы смежности.
 * @param[in] a Симметричные маски смежности действующих вершин.
 * @param[in] size Число вершин, не более 64.
 * @return Лексикографически упорядоченный список рёбер без повторов. В каждой паре
 *         первым стоит меньший индекс.
 */
inline Edges pairs(const Rows& a, int size) {
    Edges out;
    for (int u = 0; u < size; u++) {
        U row = a[u] & ~low(u + 1);
        while (row)
            out.emplace_back(u, pop(row));
    }
    return out;
}

// -1, если превышен порог или есть недостижимая пара. Для порога 2
// замкнутые шары строятся одним объединением масок соседей.
/**
 * @brief Вычисляет диаметр поиском в ширину из каждой вершины.
 *
 * На каждом шаге обход объединяет маски соседей текущего слоя и исключает уже
 * посещённые вершины. Проверка прекращается, как только из очередного источника
 * не удаётся достичь всех вершин за отведённое число шагов.
 *
 * @param[in] a Маски смежности графа.
 * @param[in] size Число вершин графа от 2 до 64.
 * @param[in] bound Верхняя граница диаметра в рёбрах.
 * @return Диаметр либо -1, если граф несвязен или диаметр превышает @p bound.
 */
inline int diameter(const Rows& a, int size, int bound) {
    int answer = 0;
    U full = low(size);
    for (int s = 0; s < size; ++s) {
        U seen = a[s] | bit(s), front = a[s];
        int dist = 1;
        while (seen != full) {
            if (dist >= bound || !front)
                return -1;
            front = neighbors(a, front) & ~seen;
            seen |= front;
            ++dist;
        }
        answer = std::max(answer, dist);
    }
    return answer <= bound ? answer : -1;
}

/**
 * @brief Хранит фиксированную часть графа и допустимые пары для добавления рёбер.
 *
 * На одном колесе фиксирован цикл, к которому нужно добавить хорды. На нескольких
 * колёсах хорды уже заданы в каждой копии, и поиск выбирает только внешние рёбра.
 * Начальная квота добавляемых рёбер одинакова для всех вершин.
 */
struct Problem {
    int n,         ///< Число вершин на колесе.
        k,         ///< Требуемая внутренняя степень.
        w,         ///< Число колёс.
        l,         ///< Требуемая внешняя степень.
        size,      ///< Общее число вершин.
        degree,    ///< Итоговая степень каждой вершины.
        quota;     ///< Начальная квота добавляемых рёбер на вершину.
    Rows base{},   ///< Фиксированные рёбра.
        allowed{}; ///< Пары, допустимые для добавления.

    /**
     * @brief Проверяет параметры задачи и строит маски фиксированных и допустимых рёбер.
     *
     * @param[in] n Число вершин на колесе, не менее четырёх.
     * @param[in] k Степень внутри колеса, не менее трёх и меньше @p n.
     * @param[in] w Число колёс, не менее одного. Всего допускается до 64 вершин.
     * @param[in] l Внешняя степень, нулевая для одного колеса и положительная для нескольких.
     * @param[in] h Хорды одного колеса для копирования во все колёса. Для одного колеса
     *               требуется пустой список.
     * @throws std::invalid_argument При нарушении ограничений на размеры, степени,
     *                               чётность или набор хорд.
     */
    Problem(int n, int k, int w, int l, Edges h) : n(n), k(k), w(w), l(l) {
        require(n >= 4 && n <= 64 && w >= 1 && w <= 64 / n,
                "Для точного поиска нужны N ≥ 4, W ≥ 1 и NW ≤ 64");
        size = n * w;
        require(k >= 3 && k < n && n * k % 2 == 0, "Недопустимая степень колеса или нечётное NK");
        if (w == 1)
            require(l == 0 && h.empty(), "На I требуются L=0 и пустой список хорд");
        else
            require(l >= 1 && l <= size - n && size * l % 2 == 0,
                    "Недопустимая внешняя квота или нечётное NWL");
        degree = k + l;
        quota = w == 1 ? k - 2 : l;
        normalize(n, 1, h);
        for (int offset = 0; offset < size; offset += n) {
            for (int i = 0; i < n; ++i)
                join(base, offset + i, offset + (i + 1) % n);
            for (auto [u, v] : h)
                join(base, offset + u, offset + v);
        }
        for (int i = 0; i < size; ++i) {
            if (w > 1)
                require(std::popcount(base[i]) == k, "Хорды фиксированного H не выполняют квоты");
            U forbidden = w == 1 ? base[i] | bit(i) : low(n) << (i / n * n);
            allowed[i] = low(size) & ~forbidden;
        }
    }

    /**
     * @brief Проверяет необходимые условия для достижения диаметра не более двух.
     *
     * Для нескольких колёс учитывает вершины, недостижимые за два внутренних шага,
     * и оценивает число достижимых внешних вершин с учётом возвратов и пересечения
     * замкнутых окрестностей. Для четырёх слоёв исключает также недостижимое равенство
     * в оценке числа внешних путей. Обоснования приведены в `docs/bounds.md`.
     *
     * @return Ложь, если одна из оценок исключает диаметр два. Одно колесо всегда
     *         проходит эту проверку.
     */
    bool two_possible() const {
        if (w == 1)
            return true;
        if (w == 4 && l == 3 && n == 2 * k + 3)
            return false;
        int far = 0, overlap = k + 1;
        for (int i = 0; i < n; ++i) {
            U closed = base[i] | bit(i);
            far = std::max(far, n - std::popcount(closed | neighbors(base, base[i])));
            for (int j = 0; j < i; ++j)
                overlap = std::min(overlap, std::popcount(closed & (base[j] | bit(j))));
        }
        // Distribute l external edges as evenly as possible to minimize the sum of squares.
        int q = l / (w - 1), r = l % (w - 1);
        // Each two-step walk returning to the source wheel consumes external reach.
        int h = std::max(l + far, (w - 1) * q * q + r * (2 * q + 1));
        if (far > l * (l - 1) || size - n > l * (1 + 2 * k) + l * l - h)
            return false;
        auto gain = [&](int c) {
            // Each new closed neighborhood shares at least overlap vertices with the first.
            int f = c ? std::min(n, k + 1 + (c - 1) * (k + 1 - overlap)) : 0;
            return 2 * f - c - c * c;
        };
        return size - n <= l * l + (w - 1 - r) * gain(q) + r * gain(q + 1);
    }

    /**
     * @brief Проверяет необходимые условия диаметра три при одном внешнем соседе.
     *
     * При K = 2W−4 используем ограничения на размер групп и их двудольные блоки.
     * При K = 2W−5 группы по два партнёра задают паросочетание в дополнении колеса.
     * Дополнение имеет степень два, поэтому каждый его цикл должен быть чётным.
     * Вывод условий см. в разделе 9 документа `docs/bounds.md`.
     * @return Ложь, если диаметр не меньше четырёх.
     */
    bool matching_three_possible() const {
        if (l != 1 || w < 4 || k == n - 1)
            return true;
        if (n < 2 * w - 2 || k < 2 * w - 5)
            return false;
        if (k == 2 * w - 4) {
            if (n == 4 * (w - 1) && w != 5) {
                // Запрет требует диаметра два именно у данного основания.
                for (int i = 0; i < n; ++i)
                    if ((bit(i) | base[i] | neighbors(base, base[i])) != low(n))
                        return true;
                return false;
            }
            return n < 2 * w || (w == 4 && n == 8) || n == 3 * (w - 1) || n == 4 * (w - 1);
        }
        if (k > 2 * w - 5)
            return true;
        // В случае равенства остаточные пары во всех слоях разбиваются на тройки.
        if (n != 2 * w - 2 || w % 3 == 2)
            return false;
        U unseen = low(n);
        int doubled = 0;
        while (unseen) {
            U todo = bit(pop(unseen));
            int count = 0;
            while (todo) {
                int u = pop(todo);
                ++count;
                U next = unseen & ~base[u];
                todo |= next;
                unseen &= ~next;
            }
            if (count % 2)
                return false;
            if (count == 4)
                ++doubled;
        }
        // Один C4 соответствует одной удвоенной тройке при каждом слое.
        // При остаточной степени три простые тройки распадаются на блоки K4.
        return (w * doubled) % 3 == 0 && (w - 1 - 2 * doubled != 3 || w % 4 == 0);
    }

    /**
     * @brief Оценивает диаметр снизу по росту числа вершин в регулярном дереве.
     *
     * После первого слоя каждая вершина добавляет не более `degree - 1` новых вершин.
     * Оценка Мура усиливается проверками достижимости за два и за три шага.
     *
     * @return Нижняя граница диаметра любого связного достроенного графа в рёбрах.
     */
    int lower() const {
        int d = 1, count = 1 + degree, sphere = degree;
        while (count < size) {
            sphere *= degree - 1;
            count += sphere;
            ++d;
        }
        if (d < 4 && !matching_three_possible())
            return 4;
        return d == 2 && !two_possible() ? 3 : d;
    }
};
} // namespace exact
