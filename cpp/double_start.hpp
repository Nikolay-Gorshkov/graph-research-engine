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
inline Edges rows(int n, int k, std::vector<int>* arcs = nullptr) {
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
    if (arcs) {
        const int b = product[inverse][order.back()];
        // Первая точка слева (0,0), последняя справа (b,0), так как
        // между ними есть замыкающее ребро. Обе принадлежат параболам.
        *arcs = {n - 1, 0};
        for (int i = 0; i < q; ++i) {
            if (i != 0)
                arcs->push_back(pos[left(i, product[i][i])]);
            if (i != b)
                arcs->push_back(pos[right(i, sum[product[i][i]][neg(product[b][b])])]);
        }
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

/**
 * @brief Достройка графа, уже содержащего выделенный цикл, до степени k.
 *
 * Нумеруем оставшиеся концы последовательно по вершинам и соединяем
 * первую половину со второй. Если максимальный дефицит D не превосходит
 * половины суммы S, петли невозможны. Пары, занятые ранее, откладываем.
 * Для отложенной пары uv подбираем другую пару xy, чтобы поставить ux,vy.
 * Меняем лишь дополнительные рёбра, поэтому диаметр не увеличивается.
 *
 * При S>2(k+1)D обмен всегда возможен. Среди S ориентированных пар не более
 * (k+1)D имеют начало в замкнутой окрестности u и столько же — конец
 * в замкнутой окрестности v. Сама uv исключена в обоих направлениях.
 * При меньшем S пробуем тот же алгоритм, но успех не гарантирован.
 */
inline Edges complete(Graph& g, int k) {
    std::vector<int> stubs;
    int largest = 0;
    for (int u = 0; u < g.n; ++u) {
        const int deficit = k - int(g.rows[u].size());
        if (deficit < 0 || !g.has(u, (u + 1) % g.n))
            return {};
        largest = std::max(largest, deficit);
        stubs.insert(stubs.end(), deficit, u);
    }
    const int half = int(stubs.size()) / 2;
    if (stubs.size() % 2 || largest > half)
        return {};
    Edges added, pending;
    auto join = [&](int x, int y) {
        g.add(x, y);
        added.emplace_back(x, y);
    };
    for (int i = 0; i < half; ++i) {
        const int u = stubs[i], v = stubs[half + i];
        if (g.has(u, v))
            pending.emplace_back(u, v);
        else
            join(u, v);
    }
    while (!pending.empty()) {
        auto [u, v] = pending.back();
        pending.pop_back();
        auto exchange = [&](Edges& pairs, bool linked) {
            for (auto& pair : pairs) {
                auto [x, y] = pair;
                if (u == x || v == y || g.has(u, x) || g.has(v, y))
                    std::swap(x, y);
                if (u == x || v == y || g.has(u, x) || g.has(v, y))
                    continue;
                if (linked)
                    g.erase(x, y);
                pair = pairs.back();
                pairs.pop_back();
                join(u, x);
                join(v, y);
                return true;
            }
            return false;
        };
        if (!exchange(added, true) && !exchange(pending, false))
            return {};
    }
    Edges chords;
    chords.reserve(g.n * (k - 2) / 2);
    for (int u = 0; u < g.n; ++u)
        for (int v : g.rows[u])
            if (1 < v - u && v - u < g.n - 1)
                chords.emplace_back(u, v);
    return chords;
}

/**
 * @brief Короткие сертификаты для продолжения неудачного жадного обхода.
 *
 * Каждая метка даёт одну копию. Достаточно любого префикса длины s≥2,
 * содержащего 1 и 0. Все ограничения степени заново проверяются в take.
 * Для q=16,27 метки подобраны обменами точек с минимизацией превышений
 * квот. При q=19 использована (52,4)-дуга Даскалова, см. Daskalov,
 * Wassermann, The best known (n, r)-arcs in PG(2, 19), §2,
 * https://epub.uni-bayreuth.de/id/eprint/3397/1/arcs_in_PG_2_19.pdf
 * Точке с номером i в цикле singer (a=0,b=4,c=2) отвечает 2i−44 mod 381.
 */
inline std::vector<int> copy_prefix(int q, int t) {
    if (q == 16 && t >= 3)
        return {1,   0,   2,   16,  18,  22,  27,  35,  63,  94,  107, 116, 127, 128,
                130, 132, 164, 199, 202, 205, 215, 218, 231, 244, 249, 250, 259};
    if (q == 19 && t >= 4)
        return {1,   0,   2,   10,  13,  18,  20,  26,  28,  42,  49,  55,  75,
                77,  82,  84,  87,  91,  110, 114, 117, 134, 136, 148, 149, 152,
                159, 163, 179, 190, 192, 193, 207, 217, 231, 242, 247, 252, 258,
                268, 270, 277, 296, 301, 302, 313, 315, 324, 329, 352, 360, 363};
    if (q == 27 && t >= 6)
        return {1,   0,   8,   17,  21,  25,  43,  46,  48,  51,  53,  61,  65,  66,  71,  73,
                90,  100, 119, 132, 133, 135, 149, 157, 158, 162, 197, 200, 215, 239, 250, 252,
                258, 262, 265, 273, 277, 279, 283, 305, 317, 321, 325, 330, 331, 333, 342, 344,
                346, 368, 369, 372, 373, 374, 375, 386, 387, 391, 408, 413, 421, 427, 430, 445,
                446, 448, 452, 460, 471, 475, 497, 509, 516, 524, 529, 547, 551, 560, 564, 574,
                581, 593, 595, 596, 604, 605, 606, 610, 616, 624, 627, 629, 632, 638, 641, 645,
                648, 656, 659, 663, 668, 677, 692, 700, 707, 730, 733, 736, 745, 753};
    return {};
}

/**
 * @brief Увеличивает порядок графа Зингера без увеличения диаметра.
 *
 * Общий принцип копирования см. PolarFly, §VI.A (SC 2022).
 * Пусть B=2A, где A — совершенное разностное множество порядка q+1.
 * В графе сумм на m=q²+q+1 вершинах копия точки x соединяется со всеми
 * старыми вершинами B−x, включая x при наличии петли. Любые две вершины
 * имеют общего старого соседа либо смежны, даже при повторении копий.
 *
 * Берём копии из C=z+1−B, где z,z+1 лежат в B. Тогда 0,1 лежат в C.
 * Каждая старая вершина v получает не более двух рёбер за полный проход C.
 * Действительно, x=z+1−b и v+x=b' дают b+b'=v+z+1, а в B сумма однозначно
 * определяет неупорядоченную пару по единственности ненулевых разностей.
 * Поэтому при s=n−m≥2 достаточно k≥q+1+2⌈s/(q+1)⌉ до этапа достройки.
 * В частности, при q≥8, 2≤s≤q+1, k=q+3 и чётном nk достройка гарантирована.
 * Дефицит D≤3, сумма S=2m+q+1+2−s(q+1)≥q²+q+4>6(k+1).
 *
 * Путь 0,2,−2,…,1 продолжаем путём из копий, начиная копией 1 и заканчивая
 * копией 0. Оба исходных конца имели петли. Для s=1 берём копию z.
 */
inline Edges enlarged(int n, int k, bool* reserve = nullptr) {
    if (reserve)
        *reserve = false;
    int q = 2;
    while ((q + 1) * (q + 1) + q + 2 < n)
        ++q;
    // Наибольшая подходящая степень простого.
    for (; q >= 2; --q) {
        int p = 2;
        while (q % p)
            ++p;
        int rest = q;
        while (rest % p == 0)
            rest /= p;
        if (rest == 1)
            break;
    }
    const int d = q + 1, m = q * q + d, s = n - m, t = k - d;
    // Каждые две копии имеют общего соседа. При нагрузках h_v≤t+[v∈A]
    // имеем s(s−1)≤Σ h_v(h_v−1)≤(t−1)sd+d(t+1).
    if (s <= 0 || t < 0 || (s > 1 && t < 2) || s * (s - 1) > (t - 1) * s * d + d * (t + 1))
        return {};
    auto sums = singer(m, d);
    if (sums.empty())
        return {};
    std::vector<int> capacity(m, t);
    std::vector<bool> present(m);
    for (int& x : sums) {
        ++capacity[x];
        x = 2 * x % m;
        present[x] = true;
    }
    int z = 0;
    while (!(present[z] && present[(z + 1) % m]))
        ++z;
    std::vector<int> copies;
    if (s == 1) {
        copies.push_back(z);
    } else if (2 * ((s + d - 1) / d) <= t) {
        std::vector<int> period{1, 0};
        for (int b : sums) {
            const int x = (z + 1 - b + m) % m;
            if (x > 1)
                period.push_back(x);
        }
        for (int i = 0; i < s; ++i)
            copies.push_back(period[i % d]);
        std::swap(copies[1], copies.back());
    } else {
        // При меньшем бюджете проверяем размещение копий по фактическим квотам.
        // Шаги 1, 2, 4, … взаимно просты с нечётным m. Каждый порядок
        // просматривает все точки и не зависит от состояния поиска.
        std::vector<int> free;
        auto take = [&](int x) {
            for (int b : sums)
                if (!free[(b - x + m) % m])
                    return false;
            for (int b : sums)
                --free[(b - x + m) % m];
            copies.push_back(x);
            return true;
        };
        auto traverse = [&](int step) {
            free = capacity;
            copies.clear();
            take(1);
            take(0);
            for (int x = step; x && int(copies.size()) < s; x = (x + step) % m)
                if (x != 1)
                    take(x);
        };
        for (int step = 1; step < d && int(copies.size()) < s; step *= 2)
            traverse(step);
        if (int(copies.size()) < s && reserve)
            *reserve = true;
        if (int(copies.size()) < s && m % 3)
            traverse(3);
        if (int(copies.size()) < s) {
            const auto prefix = copy_prefix(q, t);
            if (int(prefix.size()) >= s) {
                free = capacity;
                copies.clear();
                for (int j = 0; j < s; ++j)
                    if (prefix[j] < 0 || prefix[j] >= m || !take(prefix[j]))
                        return {};
            } else if (m % 5)
                traverse(5);
            if (int(copies.size()) < s)
                return {};
        }
        std::swap(copies[1], copies.back());
    }
    auto pos = [m](int x) { return x % 2 ? m - x : (x ? x - 1 : 0); };
    Graph g(n, k);
    for (int b : sums) {
        for (int x = 0; x < m; ++x) {
            const int y = (b - x + m) % m;
            if (x < y)
                g.add(pos(x), pos(y));
        }
        for (int j = 0; j < s; ++j)
            g.add(m + j, pos((b - copies[j] + m) % m));
    }
    for (int j = m; j + 1 < n; ++j)
        g.add(j, j + 1);
    return complete(g, k);
}

/**
 * @brief Проверяет разности, строит граф сумм и достраивает степени.
 *
 * Для x−y=b−b' вершина b−x=b'−y служит общим соседом x,y.
 * Если этот сосед совпал с концом, достаточно прямого ребра.
 * При нечётном n удваиваем отметки и размечаем цикл по суммам 0 и 2,
 * добавляя замыкающее ребро 0–1, если его нет. При чётном n среди
 * отметок есть пара с разностью 2. Сдвигаем её в 1,3 и идём по циклу
 * 0,1,2,−1,4,−3,…,3. Затем complete устраняет все дефициты степени.
 */
inline Edges from_basis(int n, int k, const std::vector<int>& marks) {
    if (int(marks.size()) > k || n < 3)
        return {};
    std::vector<bool> used(n), covered(n);
    for (int x : marks) {
        if (x < 0 || x >= n || used[x])
            return {};
        used[x] = true;
    }
    if (!used[0] || !used[1])
        return {};
    for (int x : marks)
        for (int y : marks)
            covered[(x + n - y) % n] = true;
    if (std::find(covered.begin(), covered.end(), false) != covered.end())
        return {};
    int offset = 0;
    if (!(n % 2)) {
        int p = 0;
        while (!(used[p] && used[(p + 2) % n]))
            ++p;
        offset = 1 - p;
    }
    auto pos = [=](int x) {
        if (n % 2)
            return x % 2 ? n - x : (x ? x - 1 : 0);
        return x % 2 ? (n + 1 - x) % n + 1 : x;
    };
    Graph g(n, k);
    for (int a : marks) {
        const int b = n % 2 ? 2 * a % n : (n + a + offset) % n;
        for (int x = 0; x < n; ++x) {
            const int y = (b - x + n) % n;
            if (x < y)
                g.add(pos(x), pos(y));
        }
    }
    if (n % 2 && !g.has(0, n - 1))
        g.add(0, n - 1);
    return complete(g, k);
}

/**
 * @brief Короткий поиск разностного базиса в циклической группе.
 *
 * Противоположные разности отвечают одной паре отметок, поэтому
 * при n≤128 все требуемые расстояния 1,…,⌊n/2⌋ помещаются в одно слово.
 * У каждой новой отметки максимизируем число дополнительных расстояний.
 * При равенстве берём первую по циклу, начиная из разных точек.
 * Доверяем только полному покрытию, неудача не даёт нижней оценки.
 */
inline Edges modular(int n, int k) {
    // Второе свидетельство отжига, уже за пределами одного слова.
    if (n == 147)
        return from_basis(n, k, {0, 1, 18, 34, 46, 60, 72, 92, 95, 97, 101, 108, 116, 138});
    const int m = n / 2;
    if (n > 128 || k * (k - 1) / 2 < m)
        return {};
    Word distance[129]{};
    for (int i = 1; i < n; ++i)
        distance[i] = bit(std::min(i, n - i) - 1);
    const Word full = ~Word{0} >> (64 - m);
    constexpr int passes = 24;
    for (int pass = 0; pass < passes; ++pass) {
        const int start = pass * n / passes;
        bool used[128]{};
        used[0] = used[1] = true;
        std::vector<int> marks{0, 1};
        Word covered = 1;
        while (int(marks.size()) < k) {
            const int a = int(marks.size());
            if (2 * (m - std::popcount(covered)) > k * (k - 1) - a * (a - 1))
                break;
            int best = -1, point = 0;
            Word next = 0;
            for (int i = 0; i < n; ++i) {
                const int x = start + i < n ? start + i : start + i - n;
                if (used[x])
                    continue;
                Word gain = 0;
                for (int y : marks)
                    gain |= distance[std::abs(x - y)];
                const int count = std::popcount(gain & ~covered);
                if (count > best) {
                    point = x;
                    best = count;
                    next = covered | gain;
                    if (count == int(marks.size()) || next == full)
                        break;
                }
            }
            marks.push_back(point);
            used[point] = true;
            covered = next;
        }
        if (covered != full)
            continue;
        if (auto chords = from_basis(n, k, marks); !chords.empty())
            return chords;
    }
    // Короткое свидетельство найдено вне GRE отжигом по числу
    // недостающих разностей. Проверяется так же, как жадные решения.
    if (n == 108)
        return from_basis(n, k, {0, 1, 3, 9, 36, 41, 43, 59, 72, 87, 91, 97});
    return {};
}

/**
 * @brief Расширение двух семейств строк замкнутыми окрестностями.
 *
 * Копия соединена с самой исходной вершиной и её соседями. Две такие
 * окрестности пересекаются по диаметру исходного графа. За один проход
 * выбираем по одной точке в каждой строке с обеих сторон, по параболам
 * y=i² и z=j²−b², где b — последняя правая строка цикла. Каждая старая
 * вершина имеет не более одной выбранной точки в своей строке и не более
 * двух среди соседей с другой стороны, по степени квадратного уравнения.
 * Начало и конец исходного цикла входят в выборку. Между ними добавляем
 * путь из копий. Их степени не превосходят d+3.
 */
inline Edges extended_rows(int n, int k, bool rescue = false) {
    int q = 3;
    while (2 * (q + 1) * (q + 1) < n)
        ++q;
    const int m = 2 * q * q, d = q + (q % 2 ? 2 * ((q + 1) / 4) : q / 2);
    const int s = n - m, t = k - d;
    // Каждая копия занимает d+1 мест. Суммарная ёмкость равна mt.
    if (s <= 0 || t < std::min(s, 3) || s * (d + 1) > m * t ||
        rescue != (s > 2 && s > 2 * q * (t / 3)))
        return {};
    std::vector<int> arcs;
    auto core = rows(m, d, &arcs);
    if (core.empty())
        return {};
    Graph g(n, core);
    for (int i = 0; i < m; ++i)
        g.add(i, (i + 1) % m);
    std::vector<int> copies;
    if (rescue) {
        // Если параболы не обеспечивают нужное число копий, пробуем
        // замкнутые окрестности по шагу 3 в порядке цикла. Концы
        // резервируем сразу, остальные берём лишь в пределах квоты t.
        std::vector<int> free(m, t);
        auto take = [&](int x) {
            if (!free[x])
                return;
            for (int y : g.rows[x])
                if (!free[y])
                    return;
            --free[x];
            for (int y : g.rows[x])
                --free[y];
            copies.push_back(x);
        };
        take(m - 1);
        take(0);
        const int step = m % 3 ? 3 : 1;
        for (int x = step; x && int(copies.size()) < s; x = (x + step) % m)
            if (x != m - 1)
                take(x);
        if (int(copies.size()) < s)
            return {};
    } else {
        // При s=1 копия m−1 уже видит вершину 0 в своей замкнутой окрестности.
        for (int j = 0; j < s; ++j)
            copies.push_back(arcs[j % (2 * q)]);
    }
    if (s > 1)
        std::swap(copies[1], copies.back());
    for (int j = 0; j < s; ++j) {
        const int x = copies[j];
        for (int y : g.rows[x])
            if (y < m)
                g.add(m + j, y);
        g.add(m + j, x);
    }
    for (int j = m; j + 1 < n; ++j)
        g.add(j, j + 1);
    return complete(g, k);
}

/**
 * @brief Три группы размера q² для любой степени простого q.
 *
 * Группа C состоит из точек (u,v) аффинной плоскости. В A(x,y) берём
 * прямую v=xu+y, в B(x,y) такую же при x≠0, а в B(0,y) прямую u=y.
 * Соединяем точки с содержащими их прямыми, а A и B с равными x —
 * полным двудольным графом. Степень 2q. Любые две точки лежат на прямой,
 * прямые разных классов x пересекаются. Прямые одного класса смежны
 * или имеют общего соседа в другой группе. От точки до любой прямой
 * можно пройти через прямую того же класса в другой группе.
 *
 * Направленной дуге u→v отвечает тройка A(u,v−u²), C(u,v),
 * B(v,v−vu) при v≠0 или B(0,u) при v=0. Каждая вершина использована
 * один раз, так как при фиксированном v≠0 отображение u→v−vu взаимно
 * однозначно. Последняя вершина тройки смежна с первой любой тройки
 * v→w. Эйлеров обход полного орграфа с петлями даёт гамильтонов цикл.
 * Идём от 0 до q−1 и обратно. По пути туда вставляем в каждой вершине
 * петлю и двуциклы со всеми большими номерами, кроме следующего.
 *
 * @param[out] flip Необязательная инволюция по номерам цикла. На прямых
 * A в координатах v=xu+y берём (y+1,x−1), на B в координатах u=xv+y
 * берём (y,x). На C действует (tu+v,(1−t²)u−tv). Его квадрат тождествен.
 * Число пар на максимальном расстоянии выведено в research/check_vertical.py.
 * При неудаче возвращает пустой вектор.
 */
inline Edges three_groups(int n, int k, std::vector<int>* flip = nullptr) {
    if (flip)
        flip->clear();
    if (n % 3 || 4 * (n / 3) > k * k)
        return {};
    int q = 2;
    while (3 * q * q < n)
        ++q;
    if (3 * q * q != n)
        return {};
    Field field(q);
    if (field.powers.empty())
        return {};
    const auto& sum = field.sum;
    const auto& product = field.product;
    std::vector<int> neg(q);
    for (int x = 0; x < q; ++x)
        for (int y = 0; y < q; ++y)
            if (!sum[x][y])
                neg[x] = y;
    std::vector<int> a(q * q), b(q * q), c(q * q);
    int pos = 0;
    auto visit = [&](int u, int v) {
        a[u * q + sum[v][neg[product[u][u]]]] = pos++;
        c[u * q + v] = pos++;
        b[v * q + (v ? sum[v][neg[product[v][u]]] : u)] = pos++;
    };
    for (int u = 0; u < q; ++u) {
        visit(u, u);
        for (int v = u + 2; v < q; ++v) {
            visit(u, v);
            visit(v, u);
        }
        if (u + 1 < q)
            visit(u, u + 1);
    }
    for (int u = q - 1; u > 0; --u)
        visit(u, u - 1);
    Graph g(n, k);
    for (int x = 0; x < q; ++x)
        for (int y = 0; y < q; ++y)
            for (int u = 0; u < q; ++u) {
                const int v = sum[product[x][u]][y];
                g.add(a[x * q + y], b[x * q + u]);
                g.add(a[x * q + y], c[u * q + v]);
                g.add(b[x * q + y], c[x ? u * q + v : y * q + u]);
            }
    auto chords = complete(g, k);
    if (flip && !chords.empty()) {
        std::vector<int> inverse(q), normalized(q * q);
        for (int x = 1; x < q; ++x)
            for (int y = 1; y < q; ++y)
                if (product[x][y] == 1)
                    inverse[x] = y;
        // Переписываем v=xu+y как u=(1/x)v−y/x. При x=0 уже имеем u=y.
        for (int x = 0; x < q; ++x)
            for (int y = 0; y < q; ++y) {
                const int intercept = x ? product[inverse[x]][neg[y]] : y;
                normalized[inverse[x] * q + intercept] = b[x * q + y];
            }
        // При q≥4 есть ненулевой элемент с t²≠1. При q=2,3 берём
        // t=0, что совпадает с вариантом λ=1 (нет корней z(z+1)=1).
        int t = 0;
        if (q >= 4) {
            t = 1;
            while (product[t][t] == 1)
                ++t;
        }
        const int coefficient = sum[1][neg[product[t][t]]];
        flip->resize(n);
        for (int x = 0; x < q; ++x)
            for (int y = 0; y < q; ++y) {
                const int i = x * q + y, j = y * q + x;
                (*flip)[a[i]] = a[sum[y][1] * q + sum[x][neg[1]]];
                (*flip)[normalized[i]] = normalized[j];
                const int u = sum[product[t][x]][y];
                const int v = sum[product[coefficient][x]][neg[product[t][y]]];
                (*flip)[c[i]] = c[u * q + v];
            }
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
    if (auto chords = sum_graph(n, k); !chords.empty())
        return chords;
    // Новые обходы не заменяют прежние успешные старты.
    bool reserve;
    auto projected = enlarged(n, k, &reserve);
    if (!projected.empty() && !reserve)
        return projected;
    if (auto chords = extended_rows(n, k); !chords.empty())
        return chords;
    if (auto chords = modular(n, k); !chords.empty())
        return chords;
    if (!projected.empty())
        return projected;
    if (auto chords = three_groups(n, k); !chords.empty())
        return chords;
    return extended_rows(n, k, true);
}
} // namespace gre::search::double_start
