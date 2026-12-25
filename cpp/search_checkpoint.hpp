#pragma once
#include "search_walk.hpp"
#include <string_view>

namespace gre::search {
// Никаких снимков памяти C++ и зависимостей от порядка байтов машины.
inline Word checksum(std::string_view bytes) {
    Word h = 14695981039346656037ULL;
    for (unsigned char c : bytes) h = (h^c)*1099511628211ULL;
    return h;
}

inline std::string save(const Problem& p, const Walk& walk) {
    std::string out("GREs01");
    auto put = [&](Word x,int bytes) {
        for (int i = 0; i < bytes; ++i) { out += char(x&255); x >>= 8; }
    };
    for (int x : {p.n,p.k,p.w,p.l,p.cap,int(p.joint)}) put(x,4);
    put(checksum(p.method),8);
    for (Word x : {walk.rng.state,walk.total,walk.stale,walk.cursor}) put(x,8);
    for (int f : walk.forbidden) put(std::uint32_t(f),4);
    auto edges = [&](const Edges& values) {
        for (auto [x,y] : values) { put(x,2); put(y,2); }
    };
    edges(walk.best.chords);
    edges(walk.best.external);
    bool different = walk.best.chords != walk.current.chords ||
                     walk.best.external != walk.current.external;
    put(different,1);
    if (different) { edges(walk.current.chords); edges(walk.current.external); }
    put(checksum(out),8);
    return out;
}

inline Walk restore(const Problem& p, std::string_view bytes) {
    const char* invalid = "Повреждена контрольная точка поиска";
    check(bytes.starts_with("GREs01") && bytes.size() >= 14,invalid);
    auto get = [&](int count) -> Word {
        check(bytes.size() >= size_t(count),invalid);
        Word v = 0;
        for (int j = 0; j < count; ++j) v |= Word(std::uint8_t(bytes[j])) << (8*j);
        bytes.remove_prefix(count);
        return v;
    };
    Word expected = checksum(bytes.substr(0,bytes.size()-8));
    auto all = bytes;
    bytes.remove_prefix(bytes.size()-8);
    check(get(8) == expected,invalid);
    bytes = all.substr(6,all.size()-14);
    for (int x : {p.n,p.k,p.w,p.l,p.cap,int(p.joint)})
        check(get(4) == Word(x),"Другая задача в контрольной точке");
    check(get(8) == checksum(p.method),"Другой метод в контрольной точке");
    Walk walk(get(8));
    walk.total = get(8);
    walk.stale = get(8);
    walk.cursor = get(8);
    for (int& f : walk.forbidden) f = int(std::uint32_t(get(4)));
    auto edges = [&](Edges& result,int count) {
        check(bytes.size() >= size_t(count)*4,invalid);
        result.reserve(count);
        for (int i = 0; i < count; ++i) {
            int u = int(get(2)), v = int(get(2));
            result.emplace_back(u,v);
        }
    };
    auto load = [&](Snapshot& snapshot) {
        edges(snapshot.chords,p.n*(p.k-2)/2);
        edges(snapshot.external,p.size()*p.l/2);
    };
    load(walk.best);
    if (get(1)) load(walk.current);
    else walk.current = walk.best;
    check(bytes.empty(),invalid);
    if (p.w > 1 && !p.joint)
        check(walk.current.chords == walk.best.chords,"Изменилось фиксированное колесо");
    return walk;
}
}
