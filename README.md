# Graph Research Engine

**Поиск графов минимального диаметра · GRE I–II Opt1**

[Результаты](#данные-исследования) · [Проверка](#проверка-результатов) · [Первый расчёт](#установка-и-первый-расчёт) · [Документация](#состав-проекта) · [Участие](https://github.com/Nikolay-Gorshkov/graph-research-engine/blob/main/CONTRIBUTING.md)

Как соединить две одинаковые сети, чтобы между любыми двумя узлами хватило двух переходов? На рисунке у каждой вершины три соседа в своём слое и один в другом. Если соединить вершины с одинаковыми номерами, для некоторых пар понадобится три перехода. Достаточно поменять местами партнёров вершин 2 и 3, а затем 4 и 5, чтобы сократить это число до двух.

![Два графа на 12 вершинах. Соединение по номеру даёт диаметр 3, обмен партнёрами в двух парах даёт диаметр 2.](docs/diameter.svg)

Каждое кольцо на рисунке — отдельный слой. Для примера возьмём вершину 0 внешнего кольца и вершину 3 внутреннего. Слева кратчайший путь идёт через внешние вершины 2 и 3. Справа из внешней вершины 2 можно сразу перейти во внутреннюю вершину 3.

## Что вычисляет GRE

**Диаметр** графа — наибольшее из расстояний между парами вершин. Расстояние измеряется числом рёбер на кратчайшем пути. Программа ищет наименьший возможный диаметр при заданных ограничениях.

1. **Спицевое колесо.** К циклу из **N** вершин добавляем хорды, то есть рёбра между несоседними вершинами цикла. В результате у каждой вершины должно быть **K** соседей.
2. **Цилиндр.** Соединяем **W** одинаковых копий колеса так, чтобы каждая вершина получила ровно **L** соседей в других копиях. Колесо, выбранное для копирования, называем основанием **H**.

| Задача | Что выбирает программа | Объём исследования |
|:---|:---|---:|
| **P** | Хорды колеса при заданных N и K | [113 задач](https://github.com/Nikolay-Gorshkov/graph-research-engine/blob/main/research/inputs/atlas.csv) |
| **R** | Межслойные рёбра при фиксированном H | [5 551 задача](https://github.com/Nikolay-Gorshkov/graph-research-engine/blob/main/research/inputs/R.csv) |
| **Q** | Лучшее соединение среди всех оптимальных оснований из P | [244 задачи](https://github.com/Nikolay-Gorshkov/graph-research-engine/blob/main/research/inputs/Q.csv) |

В основную серию входят **357 задач** — 113 задач P и 244 задачи Q. Задачи R показывают, как меняется ответ внутри каждой Q при выборе другого основания.

## Данные исследования

| Материал | Содержание |
|:---|:---|
| [Сводная таблица](https://github.com/Nikolay-Gorshkov/graph-research-engine/blob/main/research/inputs/atlas.csv) · [Нижние границы](https://github.com/Nikolay-Gorshkov/graph-research-engine/blob/main/research/inputs/lower.csv) | Минимумы основной серии и обоснования оценок снизу |
| [Графы основной серии](https://github.com/Nikolay-Gorshkov/graph-research-engine/blob/main/research/inputs/witness357.jsonl) · [Рёбра для R](https://github.com/Nikolay-Gorshkov/graph-research-engine/blob/main/research/inputs/R_edges.jsonl.gz) | Конкретные решения для независимого пересчёта расстояний |
| [Выгрузка run-492](https://github.com/Nikolay-Gorshkov/graph-research-engine/tree/main/research/run-492/) · [Версия для цитирования](https://github.com/Nikolay-Gorshkov/graph-research-engine/tree/nir-2026-12-25-r2) | Сведения об исходном запуске и снимок репозитория, на который ссылается НИР |
| [Состав проверок](https://github.com/Nikolay-Gorshkov/graph-research-engine/blob/main/research/README.md) · [Методика сверки](https://github.com/Nikolay-Gorshkov/graph-research-engine/blob/main/research/verification.md) | Как воспроизвести расчёты и интерпретировать результаты |

Таблицы относятся к зафиксированному расчёту. В ветке `main` находится текущая версия программы. При повторном запуске с ограничением времени могут измениться порядок перебора и состав найденных графов.

## Проверка результатов

Для проверки таблиц достаточно клонировать репозиторий и перейти в его корневой каталог. Собирать GRE и загружать внешнюю базу не требуется. Запускайте Python 3.11 или новее с включёнными проверками `assert`.

**Быстрая проверка** запускает десять программ.

```sh
python3 -B research/run_all.py
```

**Полная автономная проверка** включает все шестнадцать программ, в том числе контрольные переборы. Для сборки проверочных программ нужна команда `c++` с поддержкой C++20.

```sh
python3 -B research/run_all.py --full
```

Оба запуска начинаются со сверки [контрольных сумм](https://github.com/Nikolay-Gorshkov/graph-research-engine/blob/main/research/SHA256SUMS). Полные первичные реестры и рабочие журналы хранятся отдельно. [Инструкция по сверке с исходным хранилищем](https://github.com/Nikolay-Gorshkov/graph-research-engine/blob/main/research/README.md#%D1%87%D1%82%D0%BE-%D1%82%D1%80%D0%B5%D0%B1%D1%83%D0%B5%D1%82-%D0%B8%D1%81%D1%85%D0%BE%D0%B4%D0%BD%D0%BE%D0%B3%D0%BE-%D1%85%D1%80%D0%B0%D0%BD%D0%B8%D0%BB%D0%B8%D1%89%D0%B0) перечисляет операции, для которых требуется доступ к ним.

### Для каких оснований достижим диаметр два

При N = 9, K = 4, W = 2 и L = 1 подходят **41 из 169** классов оснований. В этом случае у колеса и его дополнения поровну рёбер. Дополнение соединяет те пары разных вершин, которые в колесе не смежны. Для диаметра два перестановка, задающая межслойные рёбра, должна переводить каждую такую пару в ребро колеса. Следовательно, число треугольников в колесе и его дополнении должно совпадать.

[Независимый перебор](https://github.com/Nikolay-Gorshkov/graph-research-engine/blob/main/research/triangles9.py) показывает, что **для этих параметров** совпадения чисел треугольников достаточно. Программа строит все колёса, ищет межслойные соединения без использования этого признака и сравнивает результаты с таблицами. Запуск отдельный.

```sh
python3 -B research/triangles9.py
```

## Установка и первый расчёт

Нужны Python 3.12, uv либо pip, CMake 3.20 или новее и компилятор C++23. Выполните команды в корне репозитория.

```sh
./setup.sh
./gre --version
.venv/bin/python -m pytest -q
```

Сценарий создаст окружение `.venv`, установит версии библиотек из [requirements.lock](https://github.com/Nikolay-Gorshkov/graph-research-engine/blob/main/requirements.lock) и соберёт нативный модуль. Для необязательного браузерного теста установите Playwright в отдельное окружение `scratch/ui-venv` и укажите полный путь к исполняемому файлу Chromium в `GRE_TEST_BROWSER`.

Для расчёта с параметрами рисунка используйте отдельную базу `scratch/demo`. Без параметра `--root` приложение хранит рабочую базу в `data/`.

```sh
./gre --root scratch/demo run --mode target --stage both --n 6 --k 3 --w 2 --l 1 --strategy catalog --seconds 30
./gre --root scratch/demo list --kind Q
./gre --root scratch/demo list --kind R
./gre --root scratch/demo verify
```

В чистой базе для этого примера получаются два оптимальных основания. Для одного из них минимальный диаметр соединения равен двум, для другого — трём. В строке Q границы `lb` и `ub` совпадают и равны 2, а поле `classes` содержит 21. Это число классов оптимальных соединений при принятом в программе отношении эквивалентности.

[Локальная панель](https://github.com/Nikolay-Gorshkov/graph-research-engine/blob/main/docs/ui.md) открывается командой `./gre --root scratch/demo serve --open`. На macOS для запуска с базой по умолчанию можно открыть [Запустить.command](https://github.com/Nikolay-Gorshkov/graph-research-engine/blob/main/%D0%97%D0%B0%D0%BF%D1%83%D1%81%D1%82%D0%B8%D1%82%D1%8C.command). Не запускайте одновременно два процесса записи в одну базу.

### Выгрузка и просмотр

В чистой базе после примера выше задача Q получает номер 2. В существующей базе посмотрите `id` в выводе `list`. Классы в CLI и API нумеруются с нуля.

```sh
./gre --root scratch/demo graph --id 2 --index 0 --advanced
./gre --root scratch/demo export scratch/example.graph6 --id 2 --format graph6
./gre --root scratch/demo export scratch/table.parquet --format parquet
./gre analyze scratch/table.parquet
./gre map scratch/table.parquet scratch/map.html
```

### Примеры серий

Для запуска с `--threads 4` нужны как минимум четыре доступных логических процессора.

```sh
./gre --root scratch/demo run --mode auto --stage wheel --n 4-25 --k 3-8 --seconds 60
./gre --root scratch/demo run --stage both --n 25 --k 4 --w 2 --l 1-25 --threads 4 --seconds 30
./gre --root scratch/demo run --stage cylinder --n 6 --k 3 --w 2 --l 1 --fixed 0-3,1-4,2-5 --strategy proof --seconds 10
```

Вместо длительности можно указать `--until 23:30` в местном времени компьютера. Прошедшее время означает следующие сутки. В режиме `--mode continuous` снят лимит времени. Для остановки используйте Ctrl+C. После ручной остановки или сбоя вызовите `./gre --root scratch/demo resume`. У разных экспериментов могут быть разные каталоги. Для накопления результатов выбирайте один и тот же `--root`.

### Порог, контрпример и перепроверка

```sh
./gre rules
./gre sat --n 8 --k 3 --w 2 --l 1 --cap 2 --target 2 --ms 2000 --save scratch/proof.gre
./gre replay scratch/proof.gre
./gre implicit 16 --start 10461418047367 --count 1
```

Команда `replay` читает файл, созданный предыдущей командой `sat --save`. В запросе `sat` параметр `--cap` ограничивает диаметр колеса, `--target` ограничивает искомый диаметр. Для заданного H передайте `--fixed`. Без W и L проверяется колесо. Ответ SAT даёт пример, подтверждённый UNSAT исключает порог в указанной области. UNKNOWN оставляет вопрос открытым. Автономная команда не меняет реестр. Для полноценной исследовательской сессии используйте `run`.

## Что означает результат

**P** находит минимум колеса. Колёса сравниваются с точностью до поворотов и отражений исходного цикла. **R** находит минимум цилиндра для конкретного основания H. Эквивалентность R допускает перестановку копий с сохранением номеров внутри них. **Q** сравнивает цилиндры по оптимальным H.

Проверенный граф даёт верхнюю оценку минимума в своей задаче. Равенство с обоснованной нижней оценкой доказывает минимум. При недоказанной оптимальности H результат Q отмечается как предварительный. Отдельное поле «Полный» требует покрытия всех классов. Для некоторых семейств [правило восстановления по номеру](https://github.com/Nikolay-Gorshkov/graph-research-engine/blob/main/docs/storage.md) заменяет огромный список.

Перед длительной серией сверяйте результаты с независимым эталоном. Пилот и долговременное накопление результатов требуют раздельной оценки. Не используйте завершение сессии по времени как признак полноты.

После серии выполните `./gre verify` и `./gre backup снимок-01`. Для исследования результатов подойдёт `./gre export результаты.parquet --format parquet`. При работе с пробной базой добавьте `--root scratch/demo` после `./gre` в этих командах.

## Состав проекта

- [Сборка, тестирование и генерация справочника C++](https://github.com/Nikolay-Gorshkov/graph-research-engine/blob/main/CONTRIBUTING.md)
- [Локальная панель](https://github.com/Nikolay-Gorshkov/graph-research-engine/blob/main/docs/ui.md)
- [Архитектура, статусы и API](https://github.com/Nikolay-Gorshkov/graph-research-engine/blob/main/docs/contracts.md)
- [Точный поиск, симметрия и счёт](https://github.com/Nikolay-Gorshkov/graph-research-engine/blob/main/docs/exact.md)
- [Конструкции, перестройки и расчёт расстояний](https://github.com/Nikolay-Gorshkov/graph-research-engine/blob/main/docs/search.md)
- [SAT и проверка свидетельств](https://github.com/Nikolay-Gorshkov/graph-research-engine/blob/main/docs/sat.md)
- [Хранилище, неявные каталоги и восстановление](https://github.com/Nikolay-Gorshkov/graph-research-engine/blob/main/docs/storage.md)
- [Выгрузки, импорт и DuckDB](https://github.com/Nikolay-Gorshkov/graph-research-engine/blob/main/docs/export.md)
- [Карта параметров](https://github.com/Nikolay-Gorshkov/graph-research-engine/blob/main/docs/analysis.md)

## Совместимость

Протокол баз и сохранённых сессий остаётся `0.1.1.dev0`. В активном режиме панель может получать сводку и страницу результатов вместе. При чтении каталога спицевых колёс проверенные показатели повторно используются в пределах одной проверки. [Условия совместимости и формат совместного запроса](https://github.com/Nikolay-Gorshkov/graph-research-engine/blob/main/docs/contracts.md) описывают область действия обоих изменений. Настройки размера пакета и числа узлов по умолчанию сохранены.
