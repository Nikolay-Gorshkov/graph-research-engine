/**
 * @file antipode_rows.cpp
 * @brief Проверяет достижимость диаметра два для колеса степени пять с противоположными хордами.
 *
 * Поиск назначает целые строки смежности. Для каждой пары строк проверяются
 * симметрия смежности и число путей длины не более двух. Скрипт verify.py
 * сверяет строки JSON с файлом results/anti.jsonl.
 */

// Degree five, a fixed cycle and all antipodal edges. Assign whole neighbour sets.
// Every distinct pair of rows must be symmetric and must cover the corresponding
// pair of vertices in <=2 steps. No solver dependencies or symmetry breaking.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

/// Множество вершин с нумерацией битов от нуля.
using Mask = std::uint32_t;
/// Беззнаковое слово для битовых множеств и счётчиков перебора.
using Count = std::uint64_t;

/**
 * @brief Выделяет одну позицию в маске вершин.
 *
 * @param[in] i Номер бита от 0 до 31.
 * @return Маска с единственным установленным битом i.
 */
constexpr Mask bit(int i) {
    return Mask(1) << i;
}
/// Максимальное число вершин, на которое рассчитаны массивы строк.
constexpr int MaxN = 24;

/**
 * @brief Хранит множество номеров допустимых строк в трёх 64-битных словах.
 *
 * При максимальном порядке графа помимо самой вершины и трёх обязательных
 * соседей остаётся 20 вершин. Выбор двух из них даёт 190 возможных строк.
 */
struct Domain {
    /// Номер слова задаёт частное от деления индекса на 64, позицию бита задаёт остаток.
    std::array<Count, 3> word{};

    /**
     * @brief Добавляет вариант строки в множество.
     *
     * @param[in] i Индекс варианта от 0 до 191.
     */
    void add(int i) {
        word[i / 64] |= Count(1) << (i % 64);
    }

    /**
     * @brief Подсчитывает оставшиеся варианты.
     *
     * @return Суммарное число установленных битов во всех трёх словах.
     */
    int size() const {
        return std::popcount(word[0]) + std::popcount(word[1]) + std::popcount(word[2]);
    }

    /**
     * @brief Проверяет наличие вариантов.
     *
     * @return Истина, если хотя бы одно слово ненулевое.
     */
    bool any() const {
        return word[0] || word[1] || word[2];
    }

    /**
     * @brief Пересекает два множества без изменения операндов.
     *
     * @param[in] other Варианты, прошедшие вторую проверку.
     * @return Общие для двух множеств номера строк.
     */
    Domain operator&(const Domain& other) const {
        return {{word[0] & other.word[0], word[1] & other.word[1], word[2] & other.word[2]}};
    }

    /**
     * @brief Удаляет наименьший оставшийся индекс.
     *
     * @return Удалённый индекс.
     * @throws std::logic_error Если множество пусто.
     */
    int take() {
        for (int j = 0; j < 3; ++j)
            if (word[j]) {
                int k = std::countr_zero(word[j]);
                word[j] &= word[j] - 1;
                return 64 * j + k;
            }
        throw std::logic_error("empty domain");
    }
};
/// Множества допустимых строк для всех вершин.
using Domains = std::array<Domain, MaxN>;
/// Остатки допустимых затрат или нижние оценки затрат для каждой вершины.
using Bounds = std::array<int, MaxN>;

/**
 * @brief Группирует строки, совместимые с заданной строкой, по верхней границе затрат.
 */
struct Allowed {
    // At most c units of extra coverage of a single pair, c=0,...,4.
    /// Элемент k содержит индексы совместимых строк с затратами на пару не выше k.
    std::array<Domain, 5> upto{};
};

/**
 * @brief Ищет дополнение до степени пять, отбрасывая несовместимые строки.
 *
 * Объект хранит варианты строк и таблицы совместимости. Наборы допустимых
 * строк и остатки затрат передаются по ветвям рекурсии. В массиве выбранных
 * строк до нахождения решения значимы только уже назначенные позиции.
 */
struct Model {
    int n,                         ///< Чётное число вершин цикла.
        m,                         ///< Смещение противоположной вершины по циклу.
        limit;                     ///< Допустимое число избыточных путей в одной строке.
    std::array<Mask, MaxN> base{}, ///< Соседи по циклу и противоположная вершина.
        chosen{};                  ///< Окрестности вершин с назначенными строками.
    /// Все варианты масок пяти соседей для каждой вершины.
    std::vector<Mask> sets[MaxN];
    /// Элемент [i][a][j] ограничивает выбор для j при назначении варианта a вершине i.
    std::vector<std::array<Allowed, MaxN>> table[MaxN];
    /// Начальные множества всех возможных строк.
    Domains root{};
    Count calls = 0, ///< Число посещённых узлов, включая полные назначения.
        trials = 0,  ///< Число рассмотренных вариантов строк.
        dead = 0,    ///< Отказы из-за пустого множества или суммы минимальных затрат.
        spent = 0;   ///< Отказы из-за превышения лимита на уже назначенных парах.

    /**
     * @brief Строит варианты строк и накопительные таблицы совместимости.
     *
     * Из каждой вершины выходят пять рёбер и двадцать двухшаговых маршрутов без
     * возврата. Для покрытия остальных вершин нужно n − 1 маршрутов, ещё два
     * повтора неизбежны у соседей противоположной вершины. Остаётся 24 − n повторов.
     *
     * @param[in] order Число вершин.
     * @throws std::invalid_argument Если число вершин нечётно или вне диапазона 18–24.
     */
    explicit Model(int order) : n(order), m(n / 2), limit(24 - n) {
        if (n < 18 || n > 24 || n % 2)
            throw std::invalid_argument("domain");
        for (int i = 0; i < n; ++i) {
            base[i] = bit((i + n - 1) % n) | bit((i + 1) % n) | bit((i + m) % n);
            Mask forbid = base[i] | bit(i);
            for (int x = 0; x < n; ++x)
                for (int y = 0; y < x; ++y) {
                    if (forbid & (bit(x) | bit(y)))
                        continue;
                    root[i].add(int(sets[i].size()));
                    sets[i].push_back(base[i] | bit(x) | bit(y));
                }
            table[i].resize(sets[i].size());
        }
        for (int i = 0; i < n; ++i)
            for (int a = 0; a < root[i].size(); ++a) {
                Mask x = sets[i][a];
                for (int j = 0; j < n; ++j)
                    if (i != j) {
                        Allowed& ok = table[i][a][j];
                        for (int b = 0; b < root[j].size(); ++b) {
                            Mask y = sets[j][b];
                            // Both rows must agree on whether the undirected edge exists.
                            if (bool(x & bit(j)) != bool(y & bit(i)))
                                continue;
                            int c = cost(i, x, j, y);
                            if (c < 0 || c > limit)
                                continue;
                            for (int k = c; k <= 4; ++k)
                                ok.upto[k].add(b);
                        }
                    }
            }
    }

    /**
     * @brief Подсчитывает избыток коротких путей между двумя вершинами.
     *
     * При смещении m ± 1 учтён обязательный повтор. До противоположной хорды
     * можно сделать шаг по циклу или пройти тот же шаг после неё.
     *
     * @param[in] i Первая вершина.
     * @param[in] x Вариант окрестности i.
     * @param[in] j Вторая вершина, отличная от i.
     * @param[in] y Вариант окрестности j.
     * @return Число общих соседей плюс признак смежности за вычетом обязательных путей.
     *         Отрицательное значение исключает пару.
     */
    int cost(int i, Mask x, int j, Mask y) const {
        int direct = bool(x & bit(j));
        int repeat = std::abs(i - j) == m - 1 || std::abs(i - j) == m + 1;
        return direct + std::popcount(x & y) - 1 - repeat;
    }

    /**
     * @brief Перебирает строки вершины с наименьшим числом вариантов и уточняет ограничения.
     *
     * Затраты на уже назначенную пару вычитаются из лимитов обеих вершин. Для каждой
     * будущей пары берётся минимум по совместимым строкам. Сумма этих минимумов
     * должна укладываться в остаток лимита выбранной вершины.
     *
     * @param[in] domains Допустимые индексы строк для каждой свободной вершины.
     * @param[in] spare Остаток лимита для каждой строки.
     * @param[in] free Маска вершин без назначенных строк.
     * @return Истина при первом полном решении. Его строки сохраняются в chosen.
     * @throws std::logic_error Если пропущена непокрытая пара или в полном решении
     *                          у строки остался ненулевой лимит.
     */
    bool search(const Domains& domains, const Bounds& spare, Mask free) {
        ++calls;
        if (!free) {
            for (int i = 0; i < n; ++i)
                if (spare[i] != 0)
                    throw std::logic_error("row sum");
            return true;
        }
        int i = -1, size = 999;
        for (int j = 0; j < n; ++j)
            if (free & bit(j)) {
                int s = domains[j].size();
                if (s < size) {
                    size = s;
                    i = j;
                }
            }
        auto choices = domains[i];
        while (choices.any()) {
            int number = choices.take();
            ++trials;
            Bounds budget = spare;
            Mask x = sets[i][number];
            bool ok = true;
            // Each assigned pair has a known cost. The unassigned vertices have
            // individual nonnegative costs, so overdrawing a row is impossible.
            for (int j = 0; j < n; ++j)
                if (!(free & bit(j))) {
                    int c = cost(i, x, j, chosen[j]);
                    if (c < 0)
                        throw std::logic_error("uncovered pair in filtered domain");
                    budget[i] -= c;
                    budget[j] -= c;
                    if (budget[i] < 0 || budget[j] < 0) {
                        ok = false;
                        break;
                    }
                }
            if (!ok) {
                ++spent;
                continue;
            }
            Mask next = free ^ bit(i);
            Domains narrowed{};
            Bounds minimum{};
            int lower = 0;
            const auto& row = table[i][number];
            for (int j = 0; j < n; ++j)
                if (next & bit(j)) {
                    narrowed[j] = domains[j] & row[j].upto[std::min(budget[i], 4)];
                    if (!narrowed[j].any()) {
                        ok = false;
                        break;
                    }
                    int c = 0;
                    while (!(narrowed[j] & row[j].upto[c]).any())
                        ++c;
                    minimum[j] = c;
                    lower += c;
                    if (lower > budget[i]) {
                        ok = false;
                        break;
                    }
                }
            if (!ok) {
                ++dead;
                continue;
            }
            // Reserve the minimum for every other pending pair before tightening j's domain.
            for (int j = 0; j < n; ++j)
                if (next & bit(j))
                    narrowed[j] =
                        narrowed[j] & row[j].upto[std::min(4, budget[i] - lower + minimum[j])];
            chosen[i] = x;
            if (search(narrowed, budget, next))
                return true;
        }
        return false;
    }

    /**
     * @brief Запускает поиск с исходными ограничениями и выводит запись JSON.
     *
     * В запись входят счётчики перебора и маски соседей найденного решения.
     * При отсутствии решения массив строк пуст.
     */
    void run() {
        Bounds spare{};
        spare.fill(limit);
        bool result = search(root, spare, bit(n) - 1);
        std::cout << "{\"n\":" << n << ",\"row_options\":" << root[0].size()
                  << ",\"feasible\":" << (result ? "true" : "false") << ",\"nodes\":" << calls
                  << ",\"trials\":" << trials << ",\"over_budget\":" << spent
                  << ",\"empty_or_minimum\":" << dead << ",\"rows\":[";
        if (result)
            for (int i = 0; i < n; ++i)
                std::cout << (i ? "," : "") << chosen[i];
        std::cout << "]}" << std::endl;
    }
};

/**
 * @brief Запускает отдельный поиск для каждого переданного порядка графа.
 *
 * @param[in] argc Число аргументов с учётом имени программы.
 * @param[in] argv Строки аргументов. После имени программы следуют порядки графов.
 * @return Ноль после обработки всех заказанных порядков.
 * @throws std::invalid_argument Если число не распознано или порядок не поддерживается.
 * @throws std::out_of_range Если значение не помещается в int.
 */
int main(int argc, char** argv) {
    for (int i = 1; i < argc; ++i)
        Model(std::stoi(argv[i])).run();
}
