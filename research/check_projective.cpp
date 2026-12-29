/**
 * @file check_projective.cpp
 * @brief Автономная проверка начальных колёс без Python и без резервного поиска.
 *
 * Из корня репозитория
 *     c++ -std=c++23 -O3 research/check_projective.cpp -o /tmp/check_projective
 *     /tmp/check_projective
 *     /tmp/check_projective --full
 *
 * Первый опыт требует успеха непосредственно от enlarged на всех 622 входах
 * гарантированной серии. Второй проверяет three_groups для каждой степени
 * простого q при 3q²≤4096, а также все 3≤r≤36 через общий construct.
 * Последний опыт шире, включает также эвристические ветви.
 * В нём отказ конструктора допустим и не означает невозможности диаметра два.
 * Выборки пересекаются. Вершины не перенумеровываются проверяющим кодом.
 */
#include "../cpp/double_start.hpp"
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace {
namespace start = gre::search::double_start;
constexpr int limit = 4096;

// Независимый булев квадрат замкнутой матрицы смежности. Не используем
// Graph, его методы проверки квоты, обхода и вычисления диаметра.
std::uint64_t verify(int n, int k, const gre::search::Edges& chords) {
    auto require = [&](bool ok, const char* message) {
        if (!ok)
            throw std::runtime_error(std::string(message) + " N=" + std::to_string(n) +
                                     " K=" + std::to_string(k));
    };
    require(k < n - 1 && int(chords.size()) == n * (k - 2) / 2, "Неверное число хорд");
    const int width = (n + 63) / 64;
    using Bits = std::uint64_t;
    std::vector<Bits> matrix(n * width);
    std::vector<std::vector<int>> neighbors(n);
    auto insert = [&](int v, int u) {
        auto& word = matrix[v * width + u / 64];
        const Bits bit = Bits{1} << (u % 64);
        require(!(word & bit), "Повтор ребра");
        word |= bit;
    };
    auto edge = [&](int u, int v) {
        require(0 <= u && u < n && 0 <= v && v < n && u != v, "Недопустимое ребро");
        insert(u, v);
        insert(v, u);
        neighbors[u].push_back(v);
        neighbors[v].push_back(u);
    };
    for (int v = 0; v < n; ++v) {
        insert(v, v);
        edge(v, (v + 1) % n);
    }
    for (auto [u, v] : chords)
        edge(u, v);
    std::vector<Bits> reached(width);
    for (int v = 0; v < n; ++v) {
        require(int(neighbors[v].size()) == k, "Нарушена регулярность");
        std::copy_n(&matrix[v * width], width, reached.begin());
        for (int u : neighbors[v]) {
            const Bits* row = &matrix[u * width];
            for (int j = 0; j < width; ++j)
                reached[j] |= row[j];
        }
        if (n % 64)
            reached.back() |= ~Bits{0} << (n % 64);
        for (Bits word : reached)
            require(word == ~Bits{0}, "Не все вершины достижимы за два шага");
    }
    return std::uint64_t(n) * (n - 1) / 2;
}

void guaranteed() {
    int cases = 0;
    std::uint64_t pairs = 0;
    // Независимое перечисление q=p^e по простым p и их степеням.
    for (int p = 2; p * p < limit; ++p) {
        bool prime = true;
        for (int i = 2; i * i <= p; ++i)
            if (p % i == 0)
                prime = false;
        if (!prime)
            continue;
        for (int q = p; q * q < limit; q *= p) {
            if (q < 8)
                continue;
            const int k = q + 3;
            for (int s = 2; s <= q + 1; ++s) {
                const int n = q * q + q + 1 + s;
                if (n > limit || n * k % 2)
                    continue;
                pairs += verify(n, k, start::enlarged(n, k));
                ++cases;
            }
        }
    }
    if (cases != 622)
        throw std::runtime_error("Изменился размер гарантированной серии");
    std::cout << "{\"series\":\"guaranteed\",\"cases\":" << cases << ",\"pairs\":" << pairs << "}\n"
              << std::flush;
}

void three_groups() {
    int cases = 0;
    std::uint64_t pairs = 0;
    // У степени простого ровно один различный простой делитель.
    for (int q = 2; 3 * q * q <= limit; ++q) {
        int divisors = 0, rest = q;
        for (int p = 2; p <= rest; ++p) {
            if (rest % p)
                continue;
            ++divisors;
            while (rest % p == 0)
                rest /= p;
        }
        if (divisors != 1)
            continue;
        const int n = 3 * q * q, k = 2 * q;
        std::vector<int> flip;
        pairs += verify(n, k, start::three_groups(n, k, &flip));
        if (int(flip.size()) != n)
            throw std::runtime_error("Не получена перестановка трёх групп");
        int fixed[3]{};
        for (int v = 0; v < n; ++v) {
            const int w = flip[v];
            if (w < 0 || w >= n || flip[w] != v || w % 3 != v % 3)
                throw std::runtime_error("Неверная инволюция трёх групп");
            fixed[v % 3] += v == w;
        }
        for (int count : fixed)
            if (count != q)
                throw std::runtime_error("Неверное число неподвижных вершин в группе");
        ++cases;
    }
    if (cases != 18)
        throw std::runtime_error("Изменился размер серии степеней простого");
    std::cout << "{\"series\":\"three_groups\",\"cases\":" << cases << ",\"pairs\":" << pairs
              << "}\n";
    pairs = 0;
    cases = 0;
    for (int r = 3; 3 * r * r <= limit; ++r) {
        const int n = 3 * r * r, k = 2 * r;
        pairs += verify(n, k, start::construct(n, k));
        ++cases;
    }
    std::cout << "{\"series\":\"three_groups_all\",\"cases\":" << cases << ",\"pairs\":" << pairs
              << "}\n"
              << std::flush;
}

// Для каждого N от 13 до 4096 включительно берём 4 ≤ K < числа отметок
// линейки для ⌊N/2⌋ при 2K+4 < N ≤ K²+1 и чётном NK. Исключаем ранее
// успешные прямые ветви twist, rows и sum_graph. Это проверка конструкторов,
// поэтому внешний выбор между ними и циркулянтом в search_start не учитываем.
void extended() {
    int projected = 0, rows = 0, cyclic = 0, groups = 0, skipped = 0;
    std::uint64_t pairs = 0;
    for (int n = 13; n <= limit; ++n) {
        const int stop = int(start::ruler(n / 2, limit).size());
        for (int k = 4; k < stop; ++k) {
            if (n * k % 2 || n <= 2 * k + 4 || n > k * k + 1)
                continue;
            if ((k == 5 && 20 <= n && n <= 24) || !start::rows(n, k).empty() ||
                !start::sum_graph(n, k).empty())
                continue;
            bool reserve;
            auto projected_graph = start::enlarged(n, k, &reserve);
            gre::search::Edges chords;
            if (!projected_graph.empty() && !reserve) {
                chords = std::move(projected_graph);
                ++projected;
            } else if (!(chords = start::extended_rows(n, k)).empty())
                ++rows;
            else if (!(chords = start::modular(n, k)).empty())
                ++cyclic;
            else if (!projected_graph.empty()) {
                chords = std::move(projected_graph);
                ++projected;
            } else if (!(chords = start::three_groups(n, k)).empty())
                ++groups;
            else if (!(chords = start::extended_rows(n, k, true)).empty())
                ++rows;
            else {
                ++skipped;
                continue;
            }
            pairs += verify(n, k, chords);
        }
    }
    std::cout << "{\"series\":\"extended\",\"cases\":" << projected + rows + cyclic + groups
              << ",\"projective\":" << projected << ",\"rows\":" << rows
              << ",\"modular\":" << cyclic << ",\"three_groups\":" << groups
              << ",\"skipped\":" << skipped << ",\"pairs\":" << pairs << "}\n";
}
} // namespace

int main(int argc, char** argv) {
    if (argc > 2 || (argc == 2 && std::string_view(argv[1]) != "--full")) {
        std::cerr << "check_projective [--full]\n";
        return 2;
    }
    try {
        guaranteed();
        if (argc == 2) {
            three_groups();
            extended();
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
