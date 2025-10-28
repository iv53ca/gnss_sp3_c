## Состав

- `gnss_sp3.hpp` — заголовочный «header‑only» модуль: SP3‑парсер и барицентрический Лагранж с производной.
- `process.cpp` — CLI‑утилита: читает SP3, считает траекторию/скорость/ошибки, рисует PNG через `gnuplot`.

---

## Зависимости

- **Компилятор C++17** (g++/clang++).
- **gnuplot** (для сохранения PNG):
    - macOS (Homebrew): `brew install gnuplot`
    - Ubuntu/Debian: `sudo apt-get install gnuplot`
    - Windows: установить Gnuplot for Windows и добавить в PATH.
---

## Сборка

```bash
g++ -O2 -std=c++17 process.cpp -o sp3proc
```
или
```bash
clang++ -O2 -std=c++17 process.cpp -o sp3proc
```

---

## Запуск

```bash
./sp3proc <путь/к/файлу.sp3> [--sat ID] [--order N] [--step SEC]
```

Примеры:
```bash
# Спутник C06, порядок 9, шаг 300 с
./sp3proc Stark_1D_23110700.sp3 --sat C06 --order 9 --step 300

# Если --sat не указан — берётся первый спутник из файла
./sp3proc Stark_1D_23110700.sp3
```
---

## Выходные файлы
- **`trajectory_points.txt`** — столбцы `X Y Z` (м).
- **`speed_interp.txt`** — столбцы `t_rel |v|` (сек от начала safe‑интервала, м/с).
- **`position_error_vs_time.txt`** — столбцы `t_rel ||delta_r||` (сек, м).
- **`quality_report.txt`** — краткий отчёт по качеству интерполяции и согласованию скорости.

---

## Как читать отчёт `quality_report.txt`

- `Native dt [s]` — характерный шаг исходных данных.
- `Guard [s]` и `Safe interval [...]` — границы интервала, где ошибка равномерна.
- `LOO position error` — RMS/Mean/Max ошибок позиции в метрах; RMS по **ранней/средней/поздней** трети safe‑интервала подтверждает равномерность.
- `Speed method agreement` — согласие методов скорости:
    - `RMS(|v_interp|-|v_native|)` — RMS разницы модулей скорости.
    - `Vector RMS(v_interp - v_native)` — RMS векторной разности, м/с.
    - `Rel scalar` — та же ошибка, нормированная на медиану |v|, в процентах.
