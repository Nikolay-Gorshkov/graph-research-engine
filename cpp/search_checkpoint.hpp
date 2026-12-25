/**
 * @file search_checkpoint.hpp
 * @brief Сохранение и восстановление состояния поиска в формате GREs01.
 *
 * Числа записываются младшим байтом вперёд. Размеры списков рёбер следуют из параметров задачи.
 * После загрузки графы и их оценки восстанавливаются по спискам рёбер.
 */

#pragma once
#include "search_walk.hpp"
#include <string_view>

namespace gre::search {
// Никаких снимков памяти C++ и зависимостей от порядка байтов машины.
/**
 * @brief Вычисляет 64-разрядную контрольную сумму FNV-1a.
 *
 * @param[in] bytes Последовательность байтов, включая возможные нулевые байты.
 * @return Контрольная сумма содержимого.
 */
inline Word checksum(std::string_view bytes) {
    Word h = 14695981039346656037ULL;
    for (unsigned char c : bytes)
        h = (h ^ c) * 1099511628211ULL;
    return h;
}

/**
 * @brief Записывает параметры задачи и состояние поиска в двоичную строку.
 *
 * В запись входят состояние генератора, счётчики продолжения поиска, история запретов и рёбра
 * лучшего графа. Если текущий граф отличается, его рёбра записываются отдельно. Измеренный диаметр
 * в запись не входит.
 *
 * @param[in] p Параметры графа, режим совместного поиска и имя метода.
 * @param[in] walk Траектория с подготовленными текущим и лучшим снимками.
 * @return Самостоятельная двоичная строка с заголовком и завершающей контрольной суммой.
 */
inline std::string save(const Problem& p, const Walk& walk) {
    std::string out("GREs01");
    auto put = [&](Word x, int bytes) {
        for (int i = 0; i < bytes; ++i) {
            out += char(x & 255);
            x >>= 8;
        }
    };
    for (int x : {p.n, p.k, p.w, p.l, p.cap, int(p.joint)})
        put(x, 4);
    put(checksum(p.method), 8);
    for (Word x : {walk.rng.state, walk.total, walk.stale, walk.cursor})
        put(x, 8);
    for (int f : walk.forbidden)
        put(std::uint32_t(f), 4);
    auto edges = [&](const Edges& values) {
        // Each endpoint fits in two bytes because the graph order is bounded by max_order.
        for (auto [x, y] : values) {
            put(x, 2);
            put(y, 2);
        }
    };
    edges(walk.best.chords);
    edges(walk.best.external);
    bool different =
        walk.best.chords != walk.current.chords || walk.best.external != walk.current.external;
    put(different, 1);
    if (different) {
        edges(walk.current.chords);
        edges(walk.current.external);
    }
    put(checksum(out), 8);
    return out;
}

/**
 * @brief Читает состояние поиска и проверяет совместимость с задачей.
 *
 * Сверяются размеры, степени, порог колеса, режим совместного поиска и контрольная сумма имени
 * метода. Проверка самих графов выполняется при построении Board в run().
 *
 * @param[in] p Проверенные параметры возобновляемой задачи.
 * @param[in] bytes Представление двоичной записи, полученной от save().
 * @return Состояние с собственными списками рёбер и ещё не вычисленными диаметрами.
 * @throws std::invalid_argument При неверном заголовке, размере, контрольной сумме, несовпадении
 *     сохранённых параметров или изменении фиксированного колеса.
 */
inline Walk restore(const Problem& p, std::string_view bytes) {
    const char* invalid = "Повреждена контрольная точка поиска";
    check(bytes.starts_with("GREs01") && bytes.size() >= 14, invalid);
    auto get = [&](int count) -> Word {
        check(bytes.size() >= size_t(count), invalid);
        Word v = 0;
        for (int j = 0; j < count; ++j)
            v |= Word(std::uint8_t(bytes[j])) << (8 * j);
        bytes.remove_prefix(count);
        return v;
    };
    // The checksum covers the header and payload but excludes the final eight bytes.
    Word expected = checksum(bytes.substr(0, bytes.size() - 8));
    auto all = bytes;
    bytes.remove_prefix(bytes.size() - 8);
    check(get(8) == expected, invalid);
    bytes = all.substr(6, all.size() - 14);
    for (int x : {p.n, p.k, p.w, p.l, p.cap, int(p.joint)})
        check(get(4) == Word(x), "Другая задача в контрольной точке");
    check(get(8) == checksum(p.method), "Другой метод в контрольной точке");
    Walk walk(get(8));
    walk.total = get(8);
    walk.stale = get(8);
    walk.cursor = get(8);
    for (int& f : walk.forbidden)
        f = int(std::uint32_t(get(4)));
    auto edges = [&](Edges& result, int count) {
        check(bytes.size() >= size_t(count) * 4, invalid);
        result.reserve(count);
        for (int i = 0; i < count; ++i) {
            int u = int(get(2)), v = int(get(2));
            result.emplace_back(u, v);
        }
    };
    // Both snapshot lengths follow from the degree sums, with two endpoints per edge.
    auto load = [&](Snapshot& snapshot) {
        edges(snapshot.chords, p.n * (p.k - 2) / 2);
        edges(snapshot.external, p.size() * p.l / 2);
    };
    load(walk.best);
    if (get(1))
        load(walk.current);
    else
        walk.current = walk.best;
    check(bytes.empty(), invalid);
    if (p.w > 1 && !p.joint)
        check(walk.current.chords == walk.best.chords, "Изменилось фиксированное колесо");
    return walk;
}
}
