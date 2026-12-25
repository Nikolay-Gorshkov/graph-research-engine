/**
 * @file search_run.hpp
 * @brief Управление поиском с ограничениями по времени, числу шагов и диаметру.
 *
 * Один вызов формирует начальное состояние или читает контрольную точку, выполняет доступные ходы
 * и возвращает лучший граф вместе с данными для продолжения.
 */

#pragma once
#include "search_checkpoint.hpp"
#include <memory>

namespace gre::search {
/**
 * @brief Результат одного вызова поиска с данными для его возобновления.
 *
 * Результату принадлежат снимок и двоичная строка. Счётчики вызова отделены от накопленного числа
 * шагов.
 */
struct Report {
    /// Лучший сохранённый граф и его измеренный диаметр.
    Snapshot best;
    /// Двоичная запись текущего состояния и лучшего графа для продолжения.
    std::string checkpoint;
    /// Счётчики только завершившегося вызова.
    Counters stats;
    /// Число шагов с учётом восстановленных из контрольной точки.
    Word total = 0;
    int threshold = 0, ///< Расстояние, при превышении которого пара считается дальней.
        q = 0,         ///< Число дальних пар текущего графа при этом пороге.
        best_q = 0;    ///< Число дальних пар лучшего графа при том же пороге.
};

/**
 * @brief Запускает или продолжает поиск графа с малым диаметром.
 *
 * При новом запуске пустые списки рёбер достраиваются. Ходы сравниваются по числу пар с
 * расстоянием больше порога. Порог на единицу меньше лучшего диаметра, но не ниже двух. Если оба
 * бюджета равны нулю, поиск возвращает результат без итераций. Время проверяется между шагами.
 *
 * @param[in] p Параметры графа, построения старта и принятия ходов.
 * @param[in] chords Начальные хорды. При возобновлении с фиксированным колесом непустой список
 *     сверяется со снимком.
 * @param[in] external Начальные внешние рёбра, используемые только при новом запуске.
 * @param[in] ms Бюджет времени в миллисекундах с начала вызова. Ноль отключает проверку времени.
 * @param[in] steps Бюджет шагов этого вызова. Ноль отключает ограничение по шагам.
 * @param[in] seed Начальное состояние генератора при новом запуске.
 * @param[in] bytes Контрольная точка для продолжения или пустая строка для нового поиска.
 * @param[in] restart Число шагов без нового рекорда до перезапуска. Ноль включает автоматический
 *     выбор периода.
 * @return Лучший снимок, оценки, статистика и контрольная точка текущей траектории.
 * @throws std::invalid_argument При недопустимых параметрах, отрицательных бюджетах, неверных
 *     графах или несовместимой контрольной точке.
 */
inline Report run(const Problem& p, Edges chords, Edges external, int ms, Word steps, Word seed,
                  const std::string& bytes, int restart) {
    using Clock = std::chrono::steady_clock;
    const auto deadline = Clock::now() + std::chrono::milliseconds(ms);
    p.validate();
    check(ms >= 0 && restart >= 0, "Отрицательный бюджет поиска");
    Report result;
    auto& count = result.stats;
    Walk walk(seed);
    int best_q = 0;
    auto threshold = [&] { return std::max(2, walk.best.diameter - 1); };
    if (bytes.empty()) {
        if (chords.empty())
            chords = construct_chords(p, walk.rng, p.start == "random");
        if (external.empty())
            external = construct_external(p, walk.rng, p.start == "random");
        walk.current = {std::move(chords), std::move(external)};
    } else {
        walk = restore(p, bytes);
        if (!p.joint && p.w > 1 && !chords.empty()) {
            for (auto& [x, y] : chords)
                if (x > y)
                    std::swap(x, y);
            std::sort(chords.begin(), chords.end());
            check(chords == walk.best.chords, "Другое фиксированное колесо в контрольной точке");
        }
        // Snapshots omit the diameter and score. Rebuild both before comparing resumed moves.
        Board winner(p, walk.best.chords, walk.best.external);
        walk.best.diameter = winner.g.diameter();
        if (walk.best.diameter > 2) {
            winner.score.prepare(winner.g, threshold(), false);
            best_q = winner.score.current.q;
        }
    }
    auto board = std::make_unique<Board>(p, walk.current.chords, walk.current.external);
    if (bytes.empty())
        walk.best = board->snapshot(board->g.diameter());
    if (bytes.empty() && walk.best.diameter <= 2 &&
        ((!steps && !ms) || (p.target && p.target >= walk.best.diameter))) {
        // No move can run here and the initial diameter already certifies a zero score at two.
        board->score.t = 2;
    } else
        board->score.prepare(board->g, threshold(), p.incremental);
    if (bytes.empty())
        best_q = board->score.current.q;

    // Only a lower violation count triggers a diameter check. Ties in diameter can still replace
    // the best snapshot.
    auto record = [&] {
        int q = board->score.current.q;
        if (q >= best_q)
            return;
        int d = board->g.diameter();
        if (d < 0 || d > walk.best.diameter)
            return;
        if (d < walk.best.diameter)
            ++count.improvements;
        walk.best = board->snapshot(d);
        // When the diameter drops, recompute violations against the new, tighter threshold.
        if (board->score.t != threshold())
            board->score.prepare(board->g, threshold(), p.incremental);
        best_q = board->score.current.q;
        walk.stale = 0;
    };

    auto new_start = [&] {
        Edges h = walk.best.chords;
        if (p.w == 1 || p.joint) {
            Edges trial = construct_chords(p, walk.rng, true);
            if (!p.joint || !p.cap || make_wheel(p, trial).within(p.cap))
                h = std::move(trial);
        }
        Edges e = construct_external(p, walk.rng, true);
        board = std::make_unique<Board>(p, h, e);
        board->score.prepare(board->g, threshold(), p.incremental);
        // A restart keeps the incumbent and random stream but clears the history of removed edges.
        walk.forbidden.fill(0);
        walk.stale = walk.cursor = 0;
        ++count.restarts;
        record();
    };

    const Word period = restart ? restart : std::max(160, 12 * p.size());
    const bool movable =
        ((p.joint || p.w == 1) && p.k < p.n - 1) || (p.w > 1 && p.l < p.n * (p.w - 1));
    while (movable && (steps || ms) && (!steps || count.steps < steps) &&
           (!ms || Clock::now() < deadline) && (!p.target || walk.best.diameter > p.target)) {
        // A restart or an invalid proposal consumes a step just like an evaluated move.
        ++count.steps;
        ++walk.total;
        if (walk.stale >= period) {
            new_start();
            continue;
        }
        ++walk.stale;
        Move move;
        bool guide = p.method != "random" && walk.rng.pick(4) != 0;
        bool longer = walk.stale > period / 3 && walk.rng.pick(4) == 0;
        if (!board->propose(move, walk.rng, guide, longer)) {
            ++count.rejected;
            continue;
        }
        int old = board->score.current.q;
        if (!board->apply(move, false)) {
            ++count.rejected;
            board->apply(move, true);
            continue;
        }
        count.chord_moves += move.internal;
        count.long_moves += move.count == 3;
        count.incremental += board->score.local;
        int q = board->score.evaluate(board->g);
        bool accept = q <= old || p.method == "random";
        if (p.method == "tabu") {
            // An improvement over the best score overrides the tabu history.
            if (q >= best_q && walk.tabu(move)) {
                accept = false;
                ++count.tabu;
            } else {
                accept |= q <= old + 1 + int(walk.stale * 3 / period);
            }
        } else if (p.method == "anneal" && !accept) {
            // The acceptance temperature decays with the fraction of the restart period elapsed.
            double heat = (1.0 + std::sqrt(double(old)) * .20) *
                          std::exp(-3.2 * double(walk.stale) / double(period));
            accept = walk.rng.uniform() < std::exp(-double(q - old) / heat);
        }
        if (accept) {
            ++count.accepted;
            board->score.commit();
            if (p.method == "tabu")
                walk.remember(move);
            record();
        } else
            board->apply(move, true);
    }
    walk.current = board->snapshot(-1);
    result.total = walk.total;
    result.q = board->score.current.q;
    result.best_q = best_q;
    result.threshold = board->score.t;
    result.checkpoint = save(p, walk);
    result.best = std::move(walk.best);
    return result;
}
}
