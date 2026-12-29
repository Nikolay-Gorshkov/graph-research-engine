"""Независимый малый контроль фиксированных оснований без отдельной сборки."""

from itertools import permutations

from engine import verify
from research.check_prism import bases, check


def test_prism_all_six():
    """Проверяет все четыре допустимые разметки кубического колеса на шести вершинах."""
    answers = []
    for h in bases(6, 3):
        yes = any(
            verify.check(6, 3, 2, 1, h, [(i, 6 + j) for i, j in enumerate(p)])["diameter"] == 2
            for p in permutations(range(6))
        )
        check(6, 3, h, yes)
        answers.append(yes)
    assert sorted(answers) == [False, True, True, True]
