/*
 * Исключение диаметра два для пяти одинаковых кубических колёс на шести вершинах.
 * c++ -std=c++17 -O3 check_repeats.cpp -o check_repeats && ./check_repeats
 * Независимая от этого обхода проверка — check_deficit.cpp.
 */
#include "../cpp/free_repeats.hpp"
#include <iostream>
#include <limits>

int main() {
    gre::repeats::Budget budget{std::numeric_limits<double>::infinity()};
    for (bool prism : {false, true}) {
        gre::repeats::Proof proof(budget);
        proof.prepare(prism);
        bool unresolved = proof.possible();
        std::cout << (prism ? "prism" : "K3,3") << " types=" << proof.types
                  << " roots=" << proof.roots << (unresolved ? " UNKNOWN" : " UNSAT") << std::endl;
        if (unresolved)
            return 1;
    }
    return 0;
}
