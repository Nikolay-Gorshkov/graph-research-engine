/**
 * @file double_start.hpp
 * @brief Начальные колёса диаметра два из разностных множеств и конечных полей.
 */
#pragma once
#include "search_graph.hpp"

namespace gre::search::double_start {
/**
 * @brief Полная линейка длины m с не более чем k отметками.
 *
 * Все расстояния от 0 до m представимы разностями отметок.
 * Saarela и Vanhatalo, Electronic J. Combinatorics 33(1), P1.40 (2026),
 * определения 16–17 и теоремы 18–20. Для m≥213 достаточно √(3m)+4
 * отметок. При каждом r берём наибольшее s, остаток заполняем шагами
 * длины не более r+1. Начальный отрезок 0,…,r покрывает новые расстояния.
 */
inline std::vector<int> ruler(int m, int k) {
    int r = -1, s = 0, best = k + 1;
    for (int i = 0; 4 * i * (i + 2) + 3 <= m; ++i) {
        const int left = m - (4 * i * (i + 2) + 3);
        const int j = left / (4 * i + 3);
        const int count = 4 * i + j + 3 + (left % (4 * i + 3) + i) / (i + 1);
        if (count < best) {
            best = count;
            r = i;
            s = j;
        }
    }
    // Для малых m иногда короче начальный отрезок 0,…,d−1 и шаги d
    // с укороченным последним шагом. Каждая отметка a≥d−1 покрывает
    // вычитанием отрезка все расстояния a−d+1,…,a.
    int step = 0;
    for (int d = 2; d * d <= m + 1; ++d) {
        const int count = d - 1 + (m + d) / d;
        if (count < best) {
            step = d;
            best = count;
        }
    }
    if (step) {
        std::vector<int> marks;
        for (int i = 0; i < step; ++i)
            marks.push_back(i);
        while (marks.back() < m)
            marks.push_back(std::min(m, marks.back() + step));
        return marks;
    }
    if (r < 0)
        return {};
    std::vector<int> marks{0};
    auto append = [&](int count, int gap) {
        for (int i = 0; i < count; ++i)
            marks.push_back(marks.back() + gap);
    };
    append(r, 1);
    append(1, r + 1);
    append(r, 2 * r + 1);
    append(s, 4 * r + 3);
    append(r + 1, 2 * r + 2);
    append(r, 1);
    while (marks.back() < m)
        append(1, std::min(r + 1, m - marks.back()));
    return marks;
}

/**
 * @brief Таблицы поля порядка q=p^e, при отсутствии поля powers остаётся пустым.
 *
 * При полном цикле степеней каждый ненулевой элемент кольца вычетов
 * по X^e−f(X) является степенью X и обратим. Поэтому это поле.
 */
struct Field {
    int p;
    std::vector<std::vector<int>> sum, product;
    std::vector<int> powers;
    explicit Field(int q) {
        p = 2;
        while (q % p)
            ++p;
        int rest = q;
        while (rest % p == 0)
            rest /= p;
        if (rest != 1)
            return;
        // Коэффициенты по основанию p. Выбираем соотношение X^e=f(X),
        // при котором умножение на X перебирает все q−1 ненулевых элементов.
        sum.assign(q, std::vector<int>(q));
        product = sum;
        for (int x = 0; x < q; ++x)
            for (int y = 0; y < q; ++y)
                for (int place = 1; place < q; place *= p)
                    sum[x][y] += ((x / place + y / place) % p) * place;
        for (int f = 1; f < q; ++f) {
            int x = 1;
            powers.clear();
            do {
                powers.push_back(x);
                const int lead = x * p / q;
                x = x * p % q;
                for (int i = 0; i < lead; ++i)
                    x = sum[x][f];
            } while (x != 1 && x != 0 && int(powers.size()) < q - 1);
            if (x == 1 && int(powers.size()) == q - 1)
                break;
            powers.clear();
        }
        if (powers.empty())
            return;
        for (int i = 0; i < q - 1; ++i)
            for (int j = 0; j < q - 1; ++j)
                product[powers[i]][powers[j]] = powers[(i + j) % (q - 1)];
    }
};

/**
 * @brief Разностное множество Зингера при n=q²+q+1, q — степень простого.
 *
 * Перебираем линейные переходы (x,y,z) → (y,z,cx+ay+bz) над F_q.
 * На полном проективном цикле номера точек прямой x=0 образуют искомое
 * множество (J. Singer, Trans. AMS 43, 1938, с. 377–385). Успех подтверждаем
 * прямой проверкой всех q(q+1) ненулевых разностей. Неудача лишь означает
 * переход к обычному старту. В GRE q≤63, поэтому достаточно малых таблиц.
 */
inline std::vector<int> singer(int n, int k) {
    int q = 2;
    while (q * q + q + 1 < n)
        ++q;
    if (q * q + q + 1 != n || q + 1 > k)
        return {};
    Field field(q);
    const auto& powers = field.powers;
    if (powers.empty())
        return {};
    const auto& sum = field.sum;
    const auto& product = field.product;
    const int c = powers[1 % (q - 1)];
    for (int a = 0; a < q; ++a) {
        for (int b = 0; b < q; ++b) {
            std::vector<int> marks;
            int x = 0, y = 0, z = 1;
            for (int i = 0; i < n; ++i) {
                if (i && !x && !y)
                    break;
                if (!x)
                    marks.push_back(i);
                int next = sum[product[c][x]][sum[product[a][y]][product[b][z]]];
                x = y;
                y = z;
                z = next;
            }
            if (int(marks.size()) != q + 1)
                continue;
            std::vector<bool> seen(n);
            int covered = 0;
            for (int i : marks)
                for (int j : marks) {
                    const int d = (i - j + n) % n;
                    if (!seen[d]) {
                        seen[d] = true;
                        ++covered;
                    }
                }
            if (covered == n)
                return marks;
        }
    }
    return {};
}

/**
 * @brief Дополняет отметки для нечётного n, не разрушая паросочетание.
 *
 * Начальные пары — соседние по порядку отметки. У линейки на [0,⌊n/2⌋]
 * их середина по модулю n не занята. У множества Зингера равенство
 * x−a=a−y для различных x и y противоречило бы единственности разностей.
 * Далее не занимаем середины готовых пар и проверяем каждую новую пару.
 */
inline bool pad_odd(int n, int k, std::vector<int>& marks) {
    std::vector<bool> used(n), forbidden(n);
    auto middle = [n](int x, int y) { return (x + y + ((x + y) % 2) * n) / 2 % n; };
    for (int x : marks)
        used[x] = true;
    for (int i = 1; i < int(marks.size()); i += 2)
        forbidden[middle(marks[i - 1], marks[i])] = true;
    while (int(marks.size()) < k) {
        int x = 0;
        while (x < n &&
               (used[x] || forbidden[x] || (marks.size() % 2 && used[middle(marks.back(), x)])))
            ++x;
        if (x == n)
            return false;
        if (marks.size() % 2)
            forbidden[middle(marks.back(), x)] = true;
        marks.push_back(x);
        used[x] = true;
    }
    return true;
}

/**
 * @brief Строит граф сумм, заменяет петли и переносит рёбра в нумерацию цикла.
 *
 * Если B−B содержит все разности, то для любой пары u,v найдётся общий
 * сосед z с u+z,v+z в B. Совпадение z с концом означает прямую смежность.
 * Удаляем петли и компенсируем по единице степени на каждой затронутой вершине.
 * При нечётном n имеем B=2A, где A — отметки. Суммы 0,2 дают гамильтонов
 * путь 0,2,−2,4,−4,…,1. Первая пара отметок замыкает путь в цикл.
 *
 * При n=2m сдвигаем линейку так, чтобы две суммы h,h+2 были нечётны.
 * Они дают цикл 0,h,2,h−2,4,h−4,…,h+2. Для каждой чётной суммы 2a петли
 * снимаются в a и a+m. Соединяем нижние концы с верхними следующей пары.
 * Для двух разных корней a,b сумма m+a+b вне сдвинутого отрезка [0,m]
 * по модулю n, поскольку среднее разных отметок строго внутри отрезка.
 */
inline Edges sum_graph(int n, int k) {
    const int m = n / 2;
    auto marks = ruler(m, k);
    if (marks.empty() && n % 2)
        marks = singer(n, k);
    if (marks.empty())
        return {};
    std::vector<int> pos(n);
    Edges repairs;
    if (n % 2) {
        if (!pad_odd(n, k, marks))
            return {};
        for (int i = 0; i < k; i += 2)
            repairs.emplace_back(marks[i], marks[i + 1]);
        for (int& x : marks)
            x = 2 * x % n;
        for (int i = 1; i <= m; ++i) {
            pos[2 * i] = 2 * i - 1;
            pos[n - 2 * i] = 2 * i;
        }
    } else {
        std::vector<bool> present(m + 1);
        for (int x : marks)
            present[x] = true;
        for (int x = 0; x <= m && int(marks.size()) < k; ++x)
            if (!present[x]) {
                marks.push_back(x);
                present[x] = true;
            }
        int first = 0;
        while (first + 2 <= m && !(present[first] && present[first + 2]))
            ++first;
        if (first + 2 > m || int(marks.size()) != k)
            return {};
        const int offset = 1 - first % 2, h = first + offset;
        std::vector<int> roots;
        for (int& x : marks) {
            x += offset;
            if (x % 2 == 0)
                roots.push_back(x / 2);
        }
        if (roots.size() == 1) {
            const int opposite = (2 * roots.front() + m - offset) % n;
            if (opposite <= m && present[opposite])
                return {};
        }
        for (size_t i = 0; i < roots.size(); ++i)
            repairs.emplace_back(roots[i], roots[(i + 1) % roots.size()] + m);
        for (int i = 0; i < n; i += 2) {
            pos[i] = i;
            pos[(h + n - i) % n] = i + 1;
        }
    }
    Edges chords;
    chords.reserve(n * (k - 2) / 2);
    auto add = [&](int i, int j) {
        auto [u, v] = edge(pos[i], pos[j]);
        if (1 < v - u && v - u < n - 1)
            chords.emplace_back(u, v);
    };
    for (int b : marks)
        for (int i = 0; i < n; ++i) {
            int j = (b + n - i) % n;
            if (i < j)
                add(i, j);
        }
    for (auto [x, y] : repairs)
        add(x, y);
    return chords;
}

/**
 * @brief Два семейства строк при n=2q², q — степень простого.
 *
 * Вариант конструкции McKay, Miller, Širáň, JCT B 74 (1998), 110–118.
 * Между левой строкой i и правой j соединяем y с y+ij над F_q. Две
 * вершины в разных строках одной стороны имеют общего соседа, поскольку
 * разность номеров строк обратима. Для нечётного q в левых строках берём r первых пар
 * ±α^j, в правых — r последних, где α примитивен, 0≤j<h=(q−1)/2.
 * Для r≥⌈h/2⌉ объединение покрывает все ненулевые вычеты, что даёт
 * расстояние до двух между сторонами. Внутри строки замкнутая окрестность
 * больше половины строки. При необходимости добавляем паросочетание
 * между одноимёнными строками со сдвигом i²+1.
 *
 * Для q=p^e перебираем коэффициенты по основанию p. При переносе в разряд
 * j коэффициенты 0,…,j увеличиваются на единицу по модулю p. В базисе
 * 1, α−1,…, α^(e−1)−α^(e−2) шаг равен α^j. При замыкании это α^(e−1).
 * Первые e степеней α независимы, обе стороны содержат r≥e пар шагов.
 * Тот же порядок, умноженный на α^(h−r), годится для правой стороны.
 *
 * Обходим левую и правую строки i, затем переходим к следующему индексу j.
 * Начало следующей пары сдвинуто на два постоянных шага и i(i−j).
 * Сумма i(i−j) равна половине суммы (i−j)². При указанном порядке строк
 * все кратности шагов делятся на p, включая p повторов последнего шага.
 * Поэтому цикл замыкается в нечётной характеристике.
 *
 * Для q=2^e≥4 берём одиночные шаги вместо пар, h=q−1, r=k−q≥q/2.
 * Пусть D=α^(e−1)+α^(e−2) — последний вектор базиса перечисления.
 * В сумме Σ i(i+j) по соседним индексам i,j множитель i+j есть α^t
 * для переноса в разряд t. При t<e−2 сумма i равна нулю, поскольку
 * свободны не менее двух старших битов. Для t=e−2 и t=e−1 имеем
 * по два слагаемых с разностью индексов D, включая замыкание. Итак,
 * Σ i(i+j)=D². В порядке обхода заменяем правый индекс i на i/D,
 * уменьшая остаток до D. Обмен последних двух генераторов обхода в
 * одной левой строке меняет её конечный сдвиг на D и замыкает цикл.
 */
inline Edges rows(int n, int k) {
    int q = 3;
    while (2 * q * q < n)
        ++q;
    const bool binary = q % 2 == 0;
    const int h = binary ? q - 1 : (q - 1) / 2, r = binary ? k - q : (k - q) / 2;
    if (2 * q * q != n || 2 * r < h || r > h)
        return {};
    Field field(q);
    if (field.powers.empty())
        return {};
    const auto& sum = field.sum;
    const auto& product = field.product;
    const auto& powers = field.powers;
    const int scale = powers[h - r];
    auto neg = [&](int v) { return binary ? v : product[powers[h]][v]; };
    std::vector<int> order{0}, alternate{0};
    int last = 0;
    for (int v = q; v > field.p; v /= field.p)
        ++last;
    for (int i = 1; i < q; ++i) {
        int step = 0;
        for (int v = i; v % field.p == 0; v /= field.p)
            ++step;
        order.push_back(sum[order.back()][powers[step]]);
        if (binary) {
            if (step >= last - 1)
                step = 2 * last - 1 - step;
            alternate.push_back(sum[alternate.back()][powers[step]]);
        }
    }
    int inverse = 1;
    if (binary)
        while (product[inverse][order[q / 2]] != 1)
            ++inverse;
    std::vector<int> pos(n);
    auto left = [q](int i, int y) { return i * q + y; };
    auto right = [q](int i, int y) { return q * q + i * q + y; };
    for (int a = 0, y = 0; a < q; ++a) {
        const auto& row = binary && !a ? alternate : order;
        int i = order[a], b = product[inverse][i], next = order[(a + 1) % q];
        int z = sum[sum[y][row.back()]][product[i][b]];
        for (int j = 0; j < q; ++j) {
            pos[left(i, sum[y][row[j]])] = 2 * q * a + j;
            pos[right(b, sum[z][product[scale][order[j]]])] = 2 * q * a + q + j;
        }
        y = sum[sum[z][product[scale][order.back()]]][neg(product[b][next])];
    }
    Edges chords;
    chords.reserve(n * (k - 2) / 2);
    auto add = [&](int x, int y) {
        auto [u, v] = edge(pos[x], pos[y]);
        if (1 < v - u && v - u < n - 1)
            chords.emplace_back(u, v);
    };
    for (int i = 0; i < q; ++i)
        for (int y = 0; y < q; ++y) {
            for (int j = 0; j < q; ++j)
                add(left(i, y), right(j, sum[y][product[i][j]]));
            for (int j = 0; j < r; ++j) {
                const int u = sum[y][powers[j]], v = sum[y][powers[h - r + j]];
                if (!binary || y < u)
                    add(left(i, y), left(i, u));
                if (!binary || y < v)
                    add(right(i, y), right(i, v));
            }
            if (!binary && (k - q) % 2)
                add(left(i, y), right(i, sum[sum[y][product[i][i]]][1]));
        }
    return chords;
}

/**
 * @brief K₃∗X₈ и два его сокращения для степени 5.
 *
 * Граф на 24 вершинах — конструкция Bermond, Delorme, Farhi (1982).
 * Нумерацию сверяем по открытой таблице смежности UPC
 * https://web.mat.upc.edu/francesc.comellas/delta-d/desc_g/adjacencies/adjD2/K3xX8.adj
 * После каждой пары удалений две группы по пять освободившихся концов
 * снова связываются пятью рёбрами. Порядок обхода остаётся гамильтоновым.
 * Все пары вершин для трёх порядков проверены в test_start_quality.py.
 */
inline Edges twist(int n) {
    constexpr int order[] = {3,  0, 5,  2,  1, 6,  15, 11, 20, 7,  16, 9,
                             18, 8, 17, 13, 4, 14, 23, 22, 21, 12, 19, 10};
    int pos[24], next = 0;
    for (int x : order) {
        const bool remove = (n < 24 && (x == 0 || x == 2)) || (n == 20 && (x == 4 || x == 5));
        pos[x] = remove ? -1 : next++;
    }
    Edges chords;
    auto add = [&](int i, int j) {
        auto [u, v] = edge(pos[i], pos[j]);
        if (u >= 0 && 1 < v - u && v - u < n - 1)
            chords.emplace_back(u, v);
    };
    constexpr int hexagon[] = {0, 3, 4, 1, 2, 5};
    for (int i = 0; i < 6; ++i)
        add(hexagon[i], hexagon[(i + 1) % 6]);
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            const int u = 6 + 3 * i + j;
            add(u, 2 * i);
            add(u, 2 * i + 1);
            add(15 + 3 * i + j, 15 + 3 * i + (j + 1) % 3);
            for (int t = 0; t < 3; ++t)
                add(u, 15 + 3 * t + (j + (i != t)) % 3);
        }
    if (n < 24) {
        add(1, 5);
        add(3, 5);
        for (int j = 0; j < 3; ++j)
            add(6 + j, 9 + j);
    }
    if (n == 20) {
        add(1, 3);
        add(1, 12);
        add(3, 13);
        add(12, 14);
        add(13, 14);
    }
    return chords;
}

/// Пустой результат означает, что требуется обычный поиск.
inline Edges construct(int n, int k) {
    if (n > k * k + 1 || n <= 2 * k + 4)
        return {};
    if (k == 5 && 20 <= n && n <= 24 && n % 2 == 0)
        return twist(n);
    if (auto chords = rows(n, k); !chords.empty())
        return chords;
    return sum_graph(n, k);
}
} // namespace gre::search::double_start
