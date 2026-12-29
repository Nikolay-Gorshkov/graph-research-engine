// Проверка минимума из §9.6 при q=3 для шести произвольных биекций.
// c++ -std=c++17 -O3 -Wall -Wextra -Werror research/check_three.cpp -o /tmp/check_three
// /tmp/check_three
//
// Треугольник I,J,K имеет переходы A:I→J, B:I→K, C:J→K. Считаем
// удвоенный вклад: одинаковые группы на рёбрах один раз, смешанные
// группы с третьим слоем в этом треугольнике дважды. Нижняя оценка
// действует для каждого треугольника, даже если его минимум достигается
// при других биекциях, чем минимумы остальных трёх. Совместное достижение
// проверяется в improved_profile из research/check_vertical.py.

#include <algorithm>
#include <array>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>
#include <vector>

namespace {
using Plane = std::array<int, 9>;
using Triple = std::array<int, 3>;
constexpr Plane identity{0, 1, 2, 3, 4, 5, 6, 7, 8};
constexpr Triple first{0, 1, 2};
constexpr int permutations = 362880;

void require(bool ok) {
    if (!ok) {
        throw std::logic_error("check_three: inconsistent count");
    }
}

// И точки, и метки прямых нумеруются 3x+y. Маски плоскости C.
Plane lines(bool swap) {
    Plane result{};
    for (int i : identity) {
        for (int x : first) {
            const int y = (i / 3 * x + i % 3) % 3;
            result[i] |= 1 << (swap ? 3 * y + x : 3 * x + y);
        }
    }
    return result;
}
const Plane a = lines(false), b = lines(true);
constexpr Triple vertical{7, 56, 448};

int image(int mask, const Plane& p) {
    int result = 0;
    for (int i : identity) {
        if (mask & (1 << i)) {
            result |= 1 << p[i];
        }
    }
    return result;
}

Plane move_lines(const Plane& lines, const Plane& p) {
    Plane result{};
    for (int i : identity) {
        result[i] = image(lines[i], p);
    }
    return result;
}

int missing(const Plane& left, const Plane& right) {
    int count = 0;
    for (int l : left) {
        for (int r : right) {
            count += !(l & r);
        }
    }
    return count;
}

struct Group {
    Triple blocks;
    int same;
};

// Для рёбер A и B прямые соседей C в плоскости меток имеют вид
// y=−us+v или b=−va+u. Обе системы совпадают с a. Соседи другой
// группы дают три вертикали, каждую с кратностью 3. Смешанные
// слагаемые зависят лишь от разбиения образов по исходным направлениям.
// Любая перестановка трёх имён направлений аффинна над F_3, сохраняет
// обе системы в плоскости меток и не меняет этот минимум. Поэтому
// разбиения храним без порядка, а соответствие блоков выберем позже.
std::vector<Group> partitions(std::vector<Triple>& blocks) {
    std::map<Triple, int> best;
    Plane p = identity;
    do {
        Triple sets{};
        for (int s : first) {
            sets[s] = image(vertical[s], p);
        }
        std::sort(sets.begin(), sets.end());
        int cost = missing(move_lines(a, p), a);
        for (int set : sets) {
            for (int s : first) {
                cost += 9 * !(set & vertical[s]);
            }
        }
        auto [it, inserted] = best.emplace(sets, cost);
        if (!inserted) {
            it->second = std::min(it->second, cost);
        }
    } while (std::next_permutation(p.begin(), p.end()));

    std::map<int, int> indices;
    std::vector<Group> groups;
    for (const auto& [sets, cost] : best) {
        Triple ids{};
        for (int s : first) {
            const int mask = sets[s];
            auto [it, inserted] = indices.emplace(mask, static_cast<int>(blocks.size()));
            if (inserted) {
                Triple block{};
                int k = 0;
                for (int i : identity) {
                    if (mask & (1 << i)) {
                        block.at(k++) = i;
                    }
                }
                require(k == 3);
                blocks.push_back(block);
            }
            ids[s] = it->second;
        }
        groups.push_back({ids, cost});
    }
    require(blocks.size() == 84 && groups.size() == 280);
    return groups;
}

// Один блок A и соответствующий ему блок B. Считаем в плоскости K:
// если точка не покрыта слева, пропущены три цели за вычетом прямых
// справа через неё, и наоборот. На C заранее считаются все непересечения.
// Для направлений одного блока путь через I спасает каждую такую пару.
int mixed(const Plane& left, const Triple& x, const Triple& y) {
    int cost = 0;
    for (int point : identity) {
        const int bit = 1 << point;
        int rx = 0, ry = 0;
        for (int i : first) {
            rx += !!(left[x[i]] & bit);
            ry += !!(b[y[i]] & bit);
        }
        cost += (rx == 0) * (3 - ry) + (ry == 0) * (3 - rx);
    }
    for (int i : x) {
        for (int j : y) {
            cost -= !(left[i] & b[j]);
        }
    }
    return cost;
}

int minimum(const Plane& p, const std::vector<Triple>& blocks, const std::vector<Group>& groups) {
    const Plane left = move_lines(a, p);
    const int base = missing(left, a) + missing(move_lines(b, p), b) + 2 * missing(left, b);
    int delta[84][84];
    for (int i = 0; i < 84; ++i) {
        for (int j = 0; j < 84; ++j) {
            delta[i][j] = 2 * mixed(left, blocks[i], blocks[j]);
        }
    }
    int best = std::numeric_limits<int>::max();
    for (const auto& x : groups) {
        for (const auto& y : groups) {
            Triple order = first;
            do {
                int value = base + x.same + y.same;
                for (int s : first) {
                    value += delta[x.blocks[s]][y.blocks[order[s]]];
                }
                best = std::min(best, value);
            } while (std::next_permutation(order.begin(), order.end()));
        }
    }
    return best;
}

// Группа покоординатных аффинных замен сохраняет оба семейства прямых.
// На их метках она индуцирует аффинные замены с сохранением вертикалей.
// При замене координат в J и K переставляются разбиения, но сохраняются
// их цены и все инцидентности. Поэтому достаточно двойных орбит C.
std::vector<Plane> changes() {
    std::vector<Plane> result;
    Triple x = first;
    do {
        Triple y = first;
        do {
            Plane p{};
            for (int i : identity) {
                p[i] = 3 * x[i / 3] + y[i % 3];
            }
            result.push_back(p);
        } while (std::next_permutation(y.begin(), y.end()));
    } while (std::next_permutation(x.begin(), x.end()));
    require(result.size() == 36);
    return result;
}

int rank(const Plane& p) {
    int index = 0;
    for (int i : identity) {
        index *= 9 - i;
        for (int j = i + 1; j < 9; ++j) {
            index += p[j] < p[i];
        }
    }
    return index;
}
} // namespace

int main() {
    std::vector<Triple> blocks;
    const auto groups = partitions(blocks);
    const auto transforms = changes();
    std::vector<bool> seen(permutations);
    int index = 0, representatives = 0;
    std::map<int, int> histogram;
    Plane p = identity;
    do {
        require(rank(p) == index);
        if (seen[index++]) {
            continue;
        }
        ++representatives;
        int size = 0;
        for (const auto& left : transforms) {
            for (const auto& right : transforms) {
                Plane q{};
                for (int i : identity) {
                    q[i] = left[p[right[i]]];
                }
                const int position = rank(q);
                if (!seen[position]) {
                    ++size;
                    seen[position] = true;
                }
            }
        }
        histogram[minimum(p, blocks, groups)] += size;
    } while (std::next_permutation(p.begin(), p.end()));
    require(index == permutations && std::count(seen.begin(), seen.end(), true) == permutations);
    const auto [best, count] = *histogram.begin();
    std::cout << "partitions=" << groups.size() << " orbits=" << representatives
              << " optimal_C=" << count << " twice_triangle=" << best << " h4_lower=" << 2 * best
              << '\n';
    require(representatives == 322 && best == 102 && count == 108);
}
