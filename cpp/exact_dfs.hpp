/**
 * @file exact_dfs.hpp
 * @brief Реализует поиск в глубину с возможностью продолжить перебор с контрольной точки.
 *
 * Стек хранит текущий путь и ещё не проверенные ветви каждого уровня. В контрольную
 * точку входят выбранные переходы. Их повторное выполнение восстанавливает маски графа
 * и остатки квот без записи всего стека.
 */

#pragma once
#include "exact_graph.hpp"
#include <chrono>
#include <string>

namespace exact {
/// @brief Настройки учёта симметрий, проверок допустимости и ограничения числа узлов.
struct Options {
    bool symmetry = true,  ///< Включает проверку симметрий частичных позиций.
        anchor = true,     ///< При учёте симметрий делит поиск на колесе по длине наибольшей хорды.
        prune = true,      ///< Включает проверки нижней границы, чётности и расстояний.
        all = false;       ///< Сохраняет все решения в пределах порога диаметра.
    U node_limit = 0;      ///< Лимит числа узлов. Ноль снимает ограничение.
    int anchor_length = 0; ///< Длина наибольшей хорды для отбора корня или ноль для всех длин.
};

/**
 * @brief Учитывает работу поиска и причины отсечения после запуска или восстановления.
 *
 * Каждое отсечение относится к одной из категорий, суммируемых в pruned().
 * Вынужденные рёбра и начатые корневые ветви учитываются отдельно.
 */
struct Counters {
    U nodes = 0,      ///< Попытки входа в корень или потомка с учётом раннего отсечения.
        leaves = 0,   ///< Завершённые позиции, дошедшие до проверки диаметра.
        quota = 0,    ///< Отсечения из-за нехватки кандидатов или отсутствия вариантов.
        bound = 0,    ///< Отсечения по оценке диаметра или длины якоря.
        symmetry = 0; ///< Неминимальные префиксы или готовые наборы рёбер.
    U distance = 0,   ///< Отсечения по достижимости или диаметру.
        parity = 0,   ///< Отсечения из-за нечётной суммы квот в компоненте.
        repeated = 0, ///< Отсечения из-за избытка повторных попаданий за два шага.
        forced = 0,   ///< Рёбра, выбранные по требованию квот.
        roots = 0;    ///< Попытки начать обход корня.

    /**
     * @brief Суммирует счётчики отсечений.
     * @return Сумма по шести причинам отсечения без вынужденных рёбер и корней.
     */
    U pruned() const {
        return quota + bound + symmetry + distance + parity + repeated;
    }
};

/**
 * @brief Хранит частичный набор рёбер и остатки квот по значению.
 *
 * Для выбора ребра пара должна быть свободна, а обе вершины должны нуждаться
 * в дополнительных рёбрах. При единичной квоте достаточно маски активных вершин.
 * Копия позиции позволяет исследовать потомка, сохраняя состояние родителя.
 */
struct Position {
    Rows chosen{},                       ///< Выбранные рёбра сверх фиксированных.
        free{};                          ///< Кандидаты до фильтрации по маске активных вершин.
    std::array<unsigned char, 64> rem{}; ///< Остатки квот для проверки активных вершин.
    U live = 0;                          ///< Вершины, которым ещё требуется хотя бы одно ребро.
    int opened = 1; ///< Число открытых колёс при обходе паросочетания от корня.

    /**
     * @brief Оставляет в строке кандидатов только вершины с ненулевой потребностью.
     * @param[in] u Исходная вершина.
     * @return Маска свободных соседей, которым ещё нужны рёбра.
     */
    U available(int u) const {
        return free[u] & live;
    }

    // Обе остаточные квоты положительны. Закрытая вершина исчезает
    // сразу из всех списков кандидатов благодаря пересечению с live.
    /**
     * @brief Выбирает ребро и отмечает вершины, у которых могли измениться варианты выбора.
     * @param[in] u Первый конец ребра.
     * @param[in] v Второй конец ребра.
     * @param[in,out] dirty Маска вершин для следующей проверки квот.
     * @pre Пара свободна, а остаточные квоты обоих концов положительны.
     */
    void take(int u, int v, U& dirty) {
        join(chosen, u, v);
        erase(free, u, v);
        dirty |= bit(u) | bit(v);
        for (int x : {u, v})
            if (!--rem[x]) {
                live &= ~bit(x);
                dirty |= free[x];
            }
    }

    /**
     * @brief Добавляет вынужденные рёбра, пока не проверены все затронутые вершины.
     *
     * Если число кандидатов равно остатку квоты, необходимо выбрать всех кандидатов.
     * Меньшее число кандидатов исключает завершение ветви.
     *
     * @param[in] dirty Начальная маска вершин для проверки.
     * @param[in,out] forced Общее число рёбер, выбранных по требованию квот.
     * @return Ложь при дефиците кандидатов. В этом случае вызывающий код отбрасывает
     *         частично обновлённую позицию.
     */
    bool propagate(U dirty, U& forced) {
        while ((dirty &= live) != 0) {
            int u = pop(dirty);
            U candidates = available(u);
            int b = std::popcount(candidates);
            if (b < rem[u])
                return false;
            if (b == rem[u]) {
                forced += b;
                while (candidates)
                    take(u, pop(candidates), dirty);
            }
        }
        return true;
    }

    /**
     * @brief Проверяет чётность суммы остаточных квот в каждой компоненте допустимых пар.
     *
     * Каждое дополнительное ребро расходует две единицы квоты внутри одной компоненты.
     * Нечётная сумма в компоненте исключает выполнение всех квот.
     *
     * @return Истина, если в каждой компоненте сумма остаточных квот чётна.
     */
    bool even_components() const {
        U unseen = live;
        while (unseen) {
            U visit = bit(first(unseen));
            int sum = 0;
            while (visit) {
                int u = pop(visit);
                sum += rem[u];
                unseen &= ~bit(u);
                visit |= free[u] & unseen;
            }
            if (sum % 2)
                return false;
        }
        return true;
    }
};

/// @brief Сохраняет позицию родителя и состояние перебора его потомков для возврата и повтора.
struct Frame {
    Position pos;    ///< Снимок позиции перед ветвлением.
    int pivot = -1,  ///< Опорная вершина либо -1 до выбора.
        last = -1;   ///< Последний проверенный сосед либо -1 до первого выбора.
    U remaining = 0; ///< Ещё не проверенные варианты следующего соседа.
};

/// @brief Хранит оба направления перенумерации вершин для сравнения префиксов.
struct Permutation {
    std::array<int, 64> orig{}, ///< Исходная вершина в каждой новой позиции.
        image{};                ///< Новая позиция каждой исходной вершины.

    /**
     * @brief Восстанавливает прямую перестановку по исходным индексам в новых позициях.
     * @param[in] size Число используемых индексов, не более 64.
     * @pre Первые @p size элементов orig образуют перестановку используемых вершин.
     */
    void invert(int size) {
        for (int i = 0; i < size; ++i)
            image[orig[i]] = i;
    }
};

/**
 * @brief Перебирает способы достроить заданный граф с помощью явного стека поиска.
 *
 * Объект хранит ссылку на задачу и собственные настройки, состояние обхода и результаты.
 * Поиск может делить область по длине наибольшей хорды или нумеровать колёса по порядку
 * их открытия при построении паросочетания. Для квот больше единицы до ветвления
 * выбираются вынужденные рёбра. Улучшение решения может понизить порог диаметра.
 *
 * Контрольная точка хранит положение в обходе и пороги. Решения и счётчики нужно
 * получить отдельно до перехода к новому объекту поиска.
 */
class Engine {
    const Problem& p;  ///< Ссылка на граф и ограничения степеней.
    const Options opt; ///< Настройки, скопированные при создании объекта.
    bool anchored,     ///< В корне закреплена хорда максимальной длины.
        rooted,        ///< Колёса нумеруются по мере открытия от первого колеса.
        matching;      ///< Каждой вершине требуется одно дополнительное ребро.
    int ell,           ///< Текущая длина наибольшей хорды или ноль без якоря.
        min_ell,       ///< Последняя длина при обходе корней в порядке убывания.
        initial;
    /**< Начальный порог. */       // ell=0 для единственного корня без якоря
    std::vector<Permutation> maps; ///< Перестановки для проверки частичных позиций.
    std::vector<Frame> stack;      ///< Кадры текущего пути от корня.

    // Порядок обхода зависит только от графа и квот. Снижение порога
    // после контрольной точки не меняет смысл уже выбранных ветвей.
    /**
     * @brief Готовит перестановки для раннего отсева по симметрии.
     *
     * Используются все нетождественные симметрии цикла либо обмены соседних колёс.
     * При нумерации колёс от корня сравниваются сами порядки открытия колёс.
     */
    void prepare_maps() {
        if (!opt.symmetry)
            return;
        if (p.w == 1) {
            for (int r = 0; r < p.n; ++r)
                for (int d : {-1, 1}) {
                    if (r == 0 && d == 1)
                        continue;
                    Permutation g;
                    for (int i = 0; i < p.n; ++i)
                        g.orig[i] = (r + d * i + p.n) % p.n;
                    g.invert(p.size);
                    maps.push_back(g);
                }
        } else if (!rooted) {
            // Отдельные транспозиции дают лишь раннее отсечение.
            // Для W>2 в листе выполняется независимый полный канон.
            for (int a = 0; a < p.w - 1; ++a) {
                Permutation g;
                for (int i = 0; i < p.size; ++i)
                    g.orig[i] = i + (i / p.n == a ? p.n : i / p.n == a + 1 ? -p.n : 0);
                g.invert(p.size);
                maps.push_back(g);
            }
        }
    }

    /**
     * @brief Сравнивает начало паросочетания с вариантами при других начальных колёсах.
     *
     * Колёса получают номера в порядке обнаружения. Если очередной партнёр неизвестен,
     * сравнение для этого корня откладывается до следующего выбора рёбер.
     *
     * @param[in] s Частичное паросочетание с нумерацией колёс в порядке открытия.
     * @return Ложь, если другой корень уже даёт меньшую последовательность партнёров.
     */
    bool root_minimal(const Position& s) const {
        // Известная начальная часть слова первого корня. Как только
        // очередной партнёр с одной из сторон не задан, сравнение отложено.
        int prefix = s.live ? first(s.live) : p.size;
        for (int root = 1; root < s.opened; ++root) {
            if (!s.chosen[root * p.n])
                continue;
            std::array<int, 16> order{}, rank;
            std::fill_n(rank.begin(), p.w, -1);
            rank[root] = 0;
            order[0] = root;
            int next = 1;
            for (int i = 0; i < prefix && i / p.n < next; ++i) {
                U a = s.chosen[order[i / p.n] * p.n + i % p.n];
                if (!a)
                    break;
                int partner = first(a), b = partner / p.n;
                if (rank[b] < 0) {
                    rank[b] = next;
                    order[next++] = b;
                }
                int left = first(s.chosen[i]), right = rank[b] * p.n + partner % p.n;
                if (right < left)
                    return false;
                if (right > left)
                    break;
            }
        }
        return true;
    }

    /**
     * @brief Проверяет, может ли позиция остаться минимальной по известному префиксу.
     *
     * Для паросочетаний сравниваются индексы партнёров. В остальных случаях сравнивается
     * наличие рёбер в лексикографическом порядке пар, с приоритетом выбранного ребра.
     * Неопределённая пара откладывает сравнение для данной перестановки.
     *
     * @param[in] s Позиция после последних решений о рёбрах.
     * @return Ложь, если один из проверенных образов имеет строго меньший префикс.
     */
    bool prefix_minimal(const Position& s) const {
        if (rooted)
            return root_minimal(s);
        for (auto& g : maps) {
            auto& a = g.orig;
            // При якоре сравниваемся только с образами, в которых якорь
            // тоже уже включён. С общим минимумом D_N сравниваем на выходе.
            if (anchored && !(s.chosen[a[0]] & bit(a[ell])))
                continue;
            if (matching) {
                for (int i = 0; i < p.size; ++i) {
                    if (!s.chosen[i] || !s.chosen[a[i]])
                        break;
                    int u = first(s.chosen[i]), v = g.image[first(s.chosen[a[i]])];
                    if (u > v)
                        return false;
                    if (u < v)
                        break;
                }
                continue;
            }
            bool stop = false;
            for (int u = 0; u < p.size && !stop; ++u) {
                U row = p.allowed[u] & ~low(u + 1);
                // Inspect each undirected pair only once, in increasing endpoint order.
                while (row) {
                    int v = pop(row), x = a[u], y = a[v];
                    if ((x == u && y == v) || (x == v && y == u))
                        continue;
                    bool left = s.chosen[u] & bit(v), right = s.chosen[x] & bit(y);
                    bool unknown_l = s.live & bit(u) && (s.available(u) & bit(v));
                    bool unknown_r = s.live & bit(x) && (s.available(x) & bit(y));
                    if (unknown_l || unknown_r) {
                        stop = true;
                        break;
                    }
                    if (left != right) {
                        if (right)
                            return false;
                        stop = true;
                        break;
                    }
                }
            }
        }
        return true;
    }

    /**
     * @brief Строит начальную позицию для текущего корня.
     *
     * При заданном якоре фиксируется хорда из нулевой вершины текущей длины и исключаются
     * более длинные хорды. Вне режима паросочетания выполняется проверка вынужденных рёбер.
     *
     * @param[out] s Начальная позиция для обхода при успешной инициализации.
     * @return Ложь, если при проверке квот обнаружена нехватка кандидатов.
     */
    bool begin(Position& s) const {
        s = {};
        s.live = low(p.size);
        s.free = p.allowed;
        std::fill_n(s.rem.begin(), p.size, p.quota);
        if (anchored) {
            for (int i = 0; i < p.n; ++i)
                for (int j = i + 1; j < p.n; ++j)
                    if (arc(p.n, i, j) > ell)
                        erase(s.free, i, j);
            U dirty = 0;
            s.take(0, ell, dirty);
        }
        return matching || s.propagate(s.live, counts.forced);
    }

    /**
     * @brief Находит по таблице число способов заполнить квоту.
     * @param[in] b Число доступных соседей от 0 до 63.
     * @param[in] r Число требуемых соседей от 0 до @p b.
     * @return Биномиальный коэффициент для выбора @p r соседей из @p b.
     */
    static U binom(int b, int r) {
        static constexpr auto table = [] {
            std::array<Rows, 64> a{};
            for (int i = 0; i < 64; ++i) {
                a[i][0] = a[i][i] = 1;
                for (int j = 1; j < i; ++j)
                    a[i][j] = a[i - 1][j] + a[i - 1][j - 1];
            }
            return a;
        }();
        return table[b][r];
    }

    /**
     * @brief Выбирает опорную вершину и варианты следующего соседа в новом кадре.
     *
     * При обходе паросочетания от корня берётся первая активная вершина и разрешается
     * открыть только следующее колесо. В остальных режимах минимизируется число способов
     * заполнить квоту вершины. Недостаток больших индексов исключает часть первых соседей.
     *
     * @param[in,out] f Новый кадр с незавершённой позицией. Пустая маска оставшихся
     *                   вариантов после вызова означает, что продолжений нет.
     */
    void choose(Frame& f) const {
        const auto& s = f.pos;
        U live = s.live;
        if (rooted) {
            f.pivot = first(live);
            if (f.pivot >= s.opened * p.n)
                return; // завершена компонента до открытия всех копий
            f.remaining = s.available(f.pivot) & low(std::min(p.size, (s.opened + 1) * p.n));
            return;
        }
        U best = ~U{};
        while (live) {
            int u = pop(live);
            U row = s.available(u);
            int b = std::popcount(row);
            U cost = matching ? b : binom(b, s.rem[u]);
            if (cost < best) {
                best = cost;
                f.pivot = u;
                f.remaining = row;
                if (cost <= 1)
                    break;
            }
        }
        if (!matching) {
            // Ранее пропущенные соседи будут запрещены. Если оставшихся
            // меньше квоты, такой выбор первого соседа заведомо невозможен.
            for (int j = 1; j < s.rem[f.pivot]; ++j)
                f.remaining &= ~bit(63 - std::countl_zero(f.remaining));
        }
    }

    /**
     * @brief Продвигает перебор в родительском кадре и строит соответствующего потомка.
     *
     * В паросочетании оба конца сразу закрываются. При больших квотах прежние варианты
     * соседа опорной вершины исключаются до проверки новых вынужденных рёбер.
     *
     * @param[in,out] f Родительский кадр, в котором перебор сдвигается за @p v.
     * @param[in] v Очередной сосед из маски оставшихся вариантов.
     * @param[out] s Дочерняя позиция, пригодная для обхода при успешном возврате.
     * @return Ложь, если потомок не может выполнить оставшиеся квоты.
     */
    bool extend(Frame& f, int v, Position& s) const {
        int u = f.pivot;
        f.last = v;
        f.remaining &= ~low(v + 1);
        s = f.pos;
        if (matching) {
            s.live &= ~(bit(u) | bit(v));
            join(s.chosen, u, v);
            if (rooted && v / p.n == s.opened)
                ++s.opened;
            return true;
        }
        U dirty = s.available(u) & low(v);
        U earlier = dirty;
        while (earlier)
            erase(s.free, u, pop(earlier));
        s.take(u, v, dirty);
        return s.propagate(dirty, counts.forced);
    }

    /**
     * @brief Применяет включённые проверки необходимых условий перед ветвлением.
     *
     * Для общих квот и небольшого остатка паросочетания проверяется чётность в компонентах.
     * Для оценки расстояний строится граф со всеми ещё допустимыми рёбрами. При пороге два
     * повторные попадания в одну вершину по уже известным путям могут исключить решение,
     * даже если в этом расширенном графе все вершины достижимы за два шага.
     *
     * @param[in] s Незавершённая позиция для проверки.
     * @return Истина, если ни одна из включённых проверок не исключила позицию.
     */
    bool feasible(const Position& s) {
        if (!opt.prune)
            return true;
        if ((!matching || std::popcount(s.live) <= 12) && !s.even_components()) {
            ++counts.parity;
            return false;
        }
        if (2 * p.degree >= p.size - 1 || ceiling > 6)
            return true;
        Rows maybe{}, known{};
        for (int i = 0; i < p.size; ++i) {
            known[i] = p.base[i] | s.chosen[i];
            maybe[i] = known[i] | ((s.live & bit(i)) ? s.available(i) : 0);
        }
        if (ceiling == 2) {
            // There are at most 1 + degree squared endpoints with multiplicity in two steps.
            int budget = 1 + p.degree * p.degree - p.size;
            for (int i = 0; i < p.size; ++i) {
                if ((bit(i) | maybe[i] | neighbors(maybe, maybe[i])) != low(p.size)) {
                    ++counts.distance;
                    return false;
                }
                if (budget <= p.degree * 2) {
                    int paths = 1;
                    U endpoints = known[i] | bit(i), row = known[i];
                    while (row) {
                        U second = known[pop(row)];
                        // Count one direct path and each step that does not return.
                        paths += std::popcount(second); // 1 прямой + deg-1 без возврата
                        endpoints |= second;
                    }
                    if (paths - std::popcount(endpoints) > budget) {
                        ++counts.repeated;
                        return false;
                    }
                }
            }
        } else if (diameter(maybe, p.size, ceiling) < 0) {
            ++counts.distance;
            return false;
        }
        return true;
    }

    /**
     * @brief Проверяет готовый граф, учитывает симметрию и сохраняет принятое решение.
     *
     * Для плотных регулярных графов диаметр определяется степенью. В других случаях
     * используется обход с порогом. Решения с якорем приводятся к полному каноническому
     * виду. При улучшении диаметра прежние результаты удаляются, если не запрошены все.
     *
     * @param[in] s Позиция с выполненными квотами всех вершин.
     */
    void leaf(const Position& s) {
        ++counts.leaves;
        // At this degree any two nonadjacent vertices must have a common neighbor.
        int d = p.degree == p.size - 1 ? 1 : 2;
        if (2 * p.degree < p.size - 1) {
            Rows a{};
            for (int i = 0; i < p.size; ++i)
                a[i] = p.base[i] | s.chosen[i];
            d = diameter(a, p.size, ceiling);
        }
        if (d < 0 || d > ceiling) {
            ++counts.distance;
            return;
        }
        Edges e = pairs(s.chosen, p.size);
        if (!opt.symmetry || anchored || (p.w > 2 && !rooted)) {
            auto c = canonical(p.n, p.w, e);
            if (!anchored && e != c.edges) {
                ++counts.symmetry;
                return;
            }
            e = std::move(c.edges);
        }
        if (!opt.all && d < ceiling) {
            solutions.clear();
            ceiling = d;
        }
        solutions.emplace_back(d, std::move(e));
    }

    /**
     * @brief Обрабатывает позицию и добавляет кадр в стек при наличии непроверенных ветвей.
     * @param[in] s Позиция для проверки симметрии, завершённости и допустимости.
     */
    void visit(Position& s) {
        if (opt.symmetry && !prefix_minimal(s)) {
            ++counts.symmetry;
            return;
        }
        if (!s.live) {
            leaf(s);
            return;
        }
        if (!feasible(s))
            return;
        auto& f = stack.emplace_back();
        f.pos = s;
        choose(f);
        if (!f.remaining) {
            ++counts.quota;
            stack.pop_back();
        }
    }

    /**
     * @brief Проверяет один корень или одного потомка и удаляет исчерпанные кадры стека.
     *
     * Если за допустимое число шагов нельзя пройти дугу длины ⌊n/2⌋ даже при движении
     * по самым длинным разрешённым хордам, корни с меньшей длиной также исключаются.
     */
    void advance() {
        ++counts.nodes;
        Position s;
        if (stack.empty()) {
            ++counts.roots;
            if (anchored && ell * ceiling < p.n / 2) {
                ++counts.bound;
                ell = min_ell - 1;
                return;
            }
            if (begin(s))
                visit(s);
            else
                ++counts.quota;
        } else {
            auto& parent = stack.back();
            if (extend(parent, first(parent.remaining), s))
                visit(s);
            else
                ++counts.quota;
        }
        while (!stack.empty() && !stack.back().remaining)
            stack.pop_back();
        if (stack.empty())
            --ell;
    }

    // Версия + параметры + режимы + H включены в контрольную сумму.
    // Данные одного уровня занимают один байт, все маски пересоздаются.
    /**
     * @brief Вычисляет контрольную сумму задачи, настроек обхода и состояния перебора.
     *
     * Лимит узлов можно менять при возобновлении. Пороги записаны в самих данных,
     * поэтому restore() может проверить новый порог диаметра отдельно.
     *
     * @param[in] bytes Содержимое контрольной точки до добавления контрольной суммы.
     * @return Беззнаковое 64-битное значение для сверки при восстановлении.
     */
    U checksum(const std::string& bytes) const {
        U hash = 14695981039346656037ULL;
        auto add = [&](U x) { hash = (hash ^ x) * 1099511628211ULL; };
        add(p.n);
        add(p.k);
        add(p.w);
        add(p.l);
        add(opt.symmetry);
        add(opt.anchor);
        add(opt.prune);
        add(opt.all);
        // При нуле сохраняем побайтную совместимость со старым EX01.
        // Часть дерева имеет свою область, даже если длина в кадре та же.
        if (opt.anchor_length)
            add(opt.anchor_length);
        for (U row : p.base)
            add(row);
        for (unsigned char c : bytes)
            add(c);
        return hash;
    }

    /**
     * @brief Проверяет контрольную точку и повторяет выборы ветвей для восстановления стека.
     *
     * Начальный порог можно понизить. Рабочий порог учитывает также лучшее значение
     * предыдущего запуска. Затраты на повтор пути исключаются из счётчиков поиска.
     *
     * @param[in] bytes Двоичная контрольная точка или пустая строка для нового поиска.
     * @throws std::invalid_argument При повреждении или несовместимости данных,
     *                               недопустимом выборе ветви либо повышении порога.
     */
    void restore(const std::string& bytes) {
        constexpr auto invalid = "Повреждённая или несовместимая контрольная точка exact";
        if (bytes.empty())
            return;
        require(bytes.size() >= 15 && bytes.size() <= std::size_t(15 + p.size * p.quota / 2) &&
                    bytes.compare(0, 4, "EX01") == 0,
                invalid);
        std::size_t end = bytes.size() - 8;
        U check = checksum(bytes.substr(0, end));
        for (int i = 0; i < 8; ++i)
            require(static_cast<unsigned char>(bytes[end + i]) == ((check >> (8 * i)) & 255),
                    invalid);
        ell = bytes[4];
        require(ell >= min_ell && ell <= (anchored ? p.n / 2 : 0) &&
                    (!opt.anchor_length || ell == opt.anchor_length),
                invalid);
        require(initial <= bytes[5], "Чтобы повысить порог exact, начните новый поиск");
        ceiling = std::min(ceiling, int(bytes[6]));
        if (end == 7)
            return;
        Position s;
        require(begin(s), invalid);
        for (std::size_t i = 7; i < end; ++i) {
            require(s.live, invalid);
            Frame& f = stack.emplace_back();
            f.pos = s;
            choose(f);
            // A zero byte marks an untried frame and can occur only at the end of the path.
            int v = bytes[i] - 1;
            if (v < 0)
                require(v == -1 && i + 1 == end, invalid);
            else {
                require(v < 64 && (f.remaining & bit(v)), invalid);
                bool ok = extend(f, v, s);
                require(ok || i + 1 == end, invalid);
            }
        }
        require(stack.back().remaining, invalid);
        counts = {};
    }

public:
    mutable Counters counts;                      ///< Статистика обхода с учётом вынужденных рёбер.
    int ceiling;                                  ///< Текущий верхний порог диаметра в рёбрах.
    std::vector<std::pair<int, Edges>> solutions; ///< Принятые диаметры и наборы рёбер.

    /**
     * @brief Готовит новый обход либо продолжает его с контрольной точки той же задачи.
     *
     * @param[in] p Проверенная задача, которая должна существовать дольше объекта поиска.
     * @param[in] threshold Положительный порог диаметра в рёбрах, ограничиваемый числом вершин.
     * @param[in] options Настройки поиска, копируемые в объект.
     * @param[in] state Результат save() или пустая строка для начала с первого корня.
     * @throws std::invalid_argument При неположительном пороге, недопустимой длине якоря
     *                               или ошибке проверки контрольной точки в restore().
     */
    Engine(const Problem& p, int threshold, Options options, const std::string& state)
        : p(p), opt(options), anchored(opt.symmetry && opt.anchor && p.w == 1),
          rooted(opt.symmetry && p.l == 1), matching(p.quota == 1), ell(anchored ? p.n / 2 : 0),
          min_ell(anchored ? (p.k + 1) / 2 : 0), initial(std::min(p.size, threshold)),
          ceiling(initial) {
        require(threshold >= 1, "Порог диаметра должен быть положительным");
        if (opt.anchor_length) {
            require(anchored, "anchor_length требует W=1, symmetry=True и anchor=True");
            require(opt.anchor_length >= min_ell && opt.anchor_length <= ell,
                    "Для длины якоря требуется ⌈K/2⌉ ≤ anchor_length ≤ ⌊N/2⌋");
            ell = min_ell = opt.anchor_length;
        }
        stack.reserve(1 + p.size * p.quota / 2);
        prepare_maps();
        restore(state);
    }

    /**
     * @brief Проверяет, пройден ли последний корень.
     * @return Истина, если выбранная область поиска исчерпана.
     */
    bool done() const {
        return ell < min_ell;
    }

    /**
     * @brief Ведёт обход до исчерпания области либо лимита времени, узлов или решений.
     *
     * При положительном бюджете времени срок проверяется после каждых 16 учтённых узлов.
     * При нулевом бюджете проверка идёт после первого шага. Лимиты узлов и решений
     * относятся к счётчикам и сохранённым результатам текущего объекта поиска.
     *
     * @param[in] ms Неотрицательный бюджет времени в миллисекундах.
     * @param[in] limit Положительный предел числа решений до приостановки.
     * @throws std::invalid_argument При отрицательном времени или неположительном лимите.
     */
    void run(int ms, int limit) {
        require(ms >= 0 && limit > 0, "Нужны ms ≥ 0 и limit > 0");
        auto deadline = std::chrono::steady_clock::now() + std::chrono::milliseconds(ms);
        if (opt.prune && ceiling < p.lower()) {
            ++counts.nodes;
            ++counts.bound;
            ell = min_ell - 1;
            return;
        }
        while (!done() && int(solutions.size()) < limit) {
            advance();
            if (opt.node_limit && counts.nodes >= opt.node_limit)
                break;
            if ((!ms || (counts.nodes & 15) == 0) && std::chrono::steady_clock::now() >= deadline)
                break;
        }
    }

    /**
     * @brief Кодирует текущий корень, пороги и выбранные ветви в контрольной точке EX01.
     *
     * Каждый кадр занимает один байт. Ноль означает отсутствие попыток, иначе хранится
     * индекс последнего соседа плюс один. Завершают запись восемь байт контрольной суммы
     * младшим байтом вперёд. Интерфейс Python возвращает решения и статистику отдельно.
     *
     * @return Двоичная контрольная точка или пустая строка при завершённом поиске.
     */
    std::string save() const {
        if (done())
            return {};
        std::string bytes = "EX01";
        bytes += char(ell);
        bytes += char(initial);
        bytes += char(ceiling);
        for (auto& f : stack)
            bytes += char(f.last + 1);
        U check = checksum(bytes);
        for (int i = 0; i < 8; ++i)
            bytes += char(check >> (8 * i));
        return bytes;
    }
};
} // namespace exact
