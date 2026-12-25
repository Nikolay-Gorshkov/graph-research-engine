# Разработка

Ядро в `cpp/` собирается как расширение Python через pybind11.
Модули в `engine/` управляют поиском и хранят результаты.
Программы в `research/` проверяют опубликованные данные независимо от сборки расширения.

## Сборка и тесты

Нужны Python 3.12, uv или pip, CMake от 3.20 и компилятор C++23.
Сценарий установки создаёт `.venv`, ставит зависимости из `requirements.lock` и собирает модуль `_native`.

```sh
./setup.sh
.venv/bin/python -m pytest -q
```

Для проверки изменений в вычислениях запустите также [контрольные переборы](research/README.md).
Они используют системный `c++` с поддержкой C++20.

```sh
python3 -B research/run_all.py --full
python3 -B research/triangles9.py
python3 -B research/chordal.py
python3 -B research/diameters.py
```

Оставляйте `assert` включённым. В автономных программах часть операций чтения и вставки
выполняется внутри проверок. Ключи `-O` для Python и `-DNDEBUG` для C++ меняют результат.

Файл `research/SHA256SUMS` охватывает исходники, данные и протоколы. При изменении
файла проверьте разницу и обновите его строку. Для `src/antipode_rows.cpp` есть
ещё одна контрольная сумма в `research/origin.json`. Изменение `engine/codec.py`
требует [повторной проверки каталогов](research/README.md#что-требует-исходного-хранилища).

## Стиль

Настройки лежат в [`.clang-format`](.clang-format), [`pyproject.toml`](pyproject.toml) и [`.editorconfig`](.editorconfig).
Для сверки используем clang-format 21 и Ruff 0.17.8.

```sh
git ls-files -z -- '*.cpp' '*.hpp' | xargs -0 clang-format --dry-run --Werror
ruff check .
ruff format --check .
git diff --check
```

В автономных проверках участки с `clang-format off` сохраняют номера строк для
диагностики `assert`. Сборку для clang-tidy можно подготовить командой
`cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_EXPORT_COMPILE_COMMANDS=ON`.

## Справочник по коду

Описания функций, параметров и возвращаемых значений пишем по-русски рядом с
объявлением C++ или в строке документации Python. Для полей Python используем
комментарий `##` перед определением. Включена проверка имён параметров.
Предупреждения Doxygen завершают сборку с ошибкой.

```sh
doxygen Doxyfile
```

Откройте `build-doxygen/html/index.html`. Для диаграмм зависимостей установите
Graphviz и выполните `GRE_HAVE_DOT=YES doxygen Doxyfile`. Сборка проверена на Doxygen 1.18.

Программы из архива специальных случаев хранятся в исходном виде. Для них
можно отдельно собрать указатель файлов и функций, не меняя архив.

```sh
python3 -m zipfile -e "research/Специальные случаи.zip" build-doxygen/cases/src
doxygen docs/Doxyfile.cases
```

Указатель откроется в `build-doxygen/cases/html/index.html`. Оба каталога с HTML
остаются локальными.
