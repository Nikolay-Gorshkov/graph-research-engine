#pragma once
#include "search_checkpoint.hpp"
#include <memory>

namespace gre::search {
struct Report {
    Snapshot best;
    std::string checkpoint;
    Counters stats;
    Word total = 0;
    int threshold = 0, q = 0, best_q = 0;
};

inline Report run(const Problem& p, Edges chords, Edges external, int ms, Word steps, Word seed,
                  const std::string& bytes, int restart) {
    using Clock = std::chrono::steady_clock;
    const auto deadline = Clock::now() + std::chrono::milliseconds(ms);
    p.validate();
    check(ms >= 0 && restart >= 0,"Отрицательный бюджет поиска");
    Report result;
    auto& count = result.stats;
    Walk walk(seed);
    int best_q = 0;
    auto threshold = [&] { return std::max(2,walk.best.diameter-1); };
    if (bytes.empty()) {
        if (chords.empty()) chords = construct_chords(p,walk.rng,p.start == "random");
        if (external.empty()) external = construct_external(p,walk.rng,p.start == "random");
        walk.current = {std::move(chords),std::move(external)};
    } else {
        walk = restore(p,bytes);
        if (!p.joint && p.w > 1 && !chords.empty()) {
            for (auto& [x,y] : chords) if (x > y) std::swap(x,y);
            std::sort(chords.begin(),chords.end());
            check(chords == walk.best.chords,"Другое фиксированное колесо в контрольной точке");
        }
        Board winner(p,walk.best.chords,walk.best.external);
        walk.best.diameter = winner.g.diameter();
        if (walk.best.diameter > 2) {
            winner.score.prepare(winner.g,threshold(),false);
            best_q = winner.score.current.q;
        }
    }
    auto board = std::make_unique<Board>(p,walk.current.chords,walk.current.external);
    if (bytes.empty()) walk.best = board->snapshot(board->g.diameter());
    if (bytes.empty() && walk.best.diameter <= 2 &&
        ((!steps && !ms) || (p.target && p.target >= walk.best.diameter))) {
        board->score.t = 2;
    } else board->score.prepare(board->g,threshold(),p.incremental);
    if (bytes.empty()) best_q = board->score.current.q;

    auto record = [&] {
        int q = board->score.current.q;
        if (q >= best_q) return;
        int d = board->g.diameter();
        if (d < 0 || d > walk.best.diameter) return;
        if (d < walk.best.diameter) ++count.improvements;
        walk.best = board->snapshot(d);
        if (board->score.t != threshold())
            board->score.prepare(board->g,threshold(),p.incremental);
        best_q = board->score.current.q;
        walk.stale = 0;
    };

    auto new_start = [&] {
        Edges h = walk.best.chords;
        if (p.w == 1 || p.joint) {
            Edges trial = construct_chords(p,walk.rng,true);
            if (!p.joint || !p.cap || make_wheel(p,trial).within(p.cap))
                h = std::move(trial);
        }
        Edges e = construct_external(p,walk.rng,true);
        board = std::make_unique<Board>(p,h,e);
        board->score.prepare(board->g,threshold(),p.incremental);
        walk.forbidden.fill(0);
        walk.stale = walk.cursor = 0;
        ++count.restarts;
        record();
    };

    const Word period = restart ? restart : std::max(160,12*p.size());
    const bool movable = ((p.joint || p.w == 1) && p.k < p.n-1)
                      || (p.w > 1 && p.l < p.n*(p.w-1));
    while (movable && (steps || ms) && (!steps || count.steps < steps)
            && (!ms || Clock::now() < deadline)
            && (!p.target || walk.best.diameter > p.target)) {
        ++count.steps;
        ++walk.total;
        if (walk.stale >= period) { new_start(); continue; }
        ++walk.stale;
        Move move;
        bool guide = p.method != "random" && walk.rng.pick(4) != 0;
        bool longer = walk.stale > period/3 && walk.rng.pick(4) == 0;
        if (!board->propose(move,walk.rng,guide,longer)) { ++count.rejected; continue; }
        int old = board->score.current.q;
        if (!board->apply(move,false)) {
            ++count.rejected;
            board->apply(move,true);
            continue;
        }
        count.chord_moves += move.internal;
        count.long_moves += move.count == 3;
        count.incremental += board->score.local;
        int q = board->score.evaluate(board->g);
        bool accept = q <= old || p.method == "random";
        if (p.method == "tabu") {
            if (q >= best_q && walk.tabu(move)) {
                accept = false;
                ++count.tabu;
            } else {
                accept |= q <= old+1+int(walk.stale*3/period);
            }
        } else if (p.method == "anneal" && !accept) {
            double heat = (1.0+std::sqrt(double(old))*.20) *
                          std::exp(-3.2*double(walk.stale)/double(period));
            accept = walk.rng.uniform() < std::exp(-double(q-old)/heat);
        }
        if (accept) {
            ++count.accepted;
            board->score.commit();
            if (p.method == "tabu") walk.remember(move);
            record();
        } else board->apply(move,true);
    }
    walk.current = board->snapshot(-1);
    result.total = walk.total;
    result.q = board->score.current.q;
    result.best_q = best_q;
    result.threshold = board->score.t;
    result.checkpoint = save(p,walk);
    result.best = std::move(walk.best);
    return result;
}
}
