# Архитектура универсального портового решателя FemEM

Дальнейшая работа идёт по [руководству агента](../agent-guide/README.md)
(`master` после PR #6). Этот файл — история контракта порта: лист γ,
порядок постпроцессоров, правила SLEPc. Его шапка и разделы 9–11
отстали от кода. `FullwaveSolver` уже считается из `run_project`.
План «не реализовывать полноволновой решатель» больше не действует.
Знак `+γ`, исходящий лист и запрет ослаблять допуски по-прежнему
действуют; их подтверждает руководство, а не раздел 9 ниже.

Статус на момент написания файла: шаги 1–3 были реализованы в библиотеке
`src/femem`, полноволновой решатель (шаги 4–6) ещё числился контрактом.
Отличия от этого текста собраны в разделе 11.

Поведение, которое проект обязан сохранить, — это то, что уже проверено
тестами на `master` и в двух открытых ветках:

- `master`: прямоугольный волновод (собственные моды, Zpv, S-параметры),
  частично заполненный волновод, связанный микрополосок;
- [PR #1](https://github.com/ggrommozeka/FemEM/pull/1), ветка
  `cursor/cpw-characteristic-impedance-6dd8`: смешанная задача Неделека + H1,
  восстановление H, Zpi и контур Ампера для микрополоска и КПВ
  (`src/test/PlanarLine.hpp`);
- [PR #2](https://github.com/ggrommozeka/FemEM/pull/2), ветка
  `cursor/fix-waveguide-sparam-gamma-ec98`: исходящий лист γ, комплексная
  постоянная распространения и нормировка порта на ∫|E|².

Реализация должна начинаться после вливания этих двух PR. Иначе она снова
соберёт граничную массу с коэффициентом −γ и снова получит |S21| > 1.

## Содержание

1. [Цели, границы и требования](#1-цели-границы-и-требования)
2. [Что уже есть: дубли и болевые точки](#2-что-уже-есть-дубли-и-болевые-точки)
3. [Доменная модель](#3-доменная-модель)
4. [Абстракции ядра](#4-абстракции-ядра)
5. [Конвейер PortSolver](#5-конвейер-portsolver)
6. [Контракт порта и полноволновой задачи](#6-контракт-порта-и-полноволновой-задачи)
7. [Проверка](#7-проверка)
8. [Расширения](#8-расширения)
9. [Раскладка, миграция, риски](#9-раскладка-миграция-риски)
10. [Открытые вопросы](#10-открытые-вопросы)
11. [Что сделано в первой реализации](#11-что-сделано-в-первой-реализации)

---

## 1. Цели, границы и требования

### 1.1. Цель

Один библиотечный конвейер принимает двумерное поперечное сечение с
разметкой материалов, проводников, стенок PEC/PMC и, при необходимости,
терминалов. На заданной частоте он возвращает моды порта:

- касательные и продольные поля E и H;
- постоянную распространения γ = α + jβ исходящей волны (β выше отсечки,
  α ниже отсечки);
- класс моды;
- нормировку;
- характеристический импеданс PI, PV и VI там, где для него заданы путь
  напряжения и контур тока.

Тот же каркас описывает трёхмерную driven-задачу. `FullwaveSolver` в этом
проекте не реализуется. Реализуется контракт, по которому он потребляет моды
порта: возбуждение, граничный член ABC, извлечение S.

### 1.2. Что в этот проект не входит

- Код решателя, сборка матриц, правки тестов и сеток.
- Реализация `FullwaveSolver`, PML, периодических стенок, анизотропии и
  потерь в металле. Для них ниже заданы точки расширения, а не алгоритм.
- Адаптивное перестроение сетки и оптимизация геометрии.
- Графический интерфейс. Приложение, если оно появится, только заполняет
  модель и показывает результат. Счёт живёт в библиотеке
  (правило из `.opencode/instructions/coding-style.md`).

### 1.3. Требования, которые уже заданы кодом

**Параллельность.** Считают `mfem::ParMesh`, `ParFiniteElementSpace`,
`HypreParMatrix`. Тесты сейчас запускаются без `mpirun`: MPI поднимается в
`main` в одиночном режиме. Библиотека обязана быть верной и при нескольких
рангах. Инициализация `MPI_Init`, `Hypre::Init`, `MFEMInitializeSlepc` и парный
`MFEMFinalizeSlepc` остаётся в `main` процесса, один раз. Это правило из
`.opencode/instructions/eigenvalue-rules.md`. Решатель PETSc не
инициализирует и не завершает.

**Стек.** MFEM (в комментариях кода зафиксирована линейка 4.9), PETSc, SLEPc,
MUMPS через PETSc `PCLU`. Комплексная арифметика MFEM идёт блоком 2×2
`ComplexOperator::HERMITIAN`: матрица Ar + j Ai хранится как

```text
[ Ar  -Ai ]
[ Ai   Ar ]
```

Собственная задача для SLEPc собирается через `MatCreateNest` из уже
преобразованных `PetscParMatrix`. Смешанная задача после этого переводит nest
в `MATAIJ`, потому что граничные неизвестные обнуляются через
`MatZeroRowsColumns` на уже собранных блоках, включая связи G и Gᵀ. Запрет
`MatConvert(MATSAME)` из правил SLEPc относится к копированию nest в nest.
Перевод nest → AIJ ради обнуления строк — отдельное, уже работающее решение,
и его надо явно оставить в правилах решателя, чтобы два требования не
спорили.

**Время.** Принята зависимость e^{+jωt}. Поля в сечении порта зависят от
продольной координаты как e^{−γ s}, где s растёт вдоль внешней нормали порта,
а

```text
γ = α + jβ,    α ≥ 0,    β ≥ 0.
```

Выше отсечки α = 0, γ = jβ, волна e^{−jβ s}. Ниже отсечки β = 0, γ = +α,
волна затухает как e^{−α s}. Лист −γ — входящая или нарастающая волна. На
пустом WR-90 он даёт фазу +βL вместо −βL и |S| вне единичного круга
(до |S21| = 17 на развёртке). Это измерение из PR #2, и оно важнее повторного
вывода формулы Грина: у разных учебников граничный член стоит с разным
знаком. Дискретный контракт этого кода такой: `VectorFEMassIntegrator` на
порту добавляется в левую часть с коэффициентом +γ (вещественная часть α,
мнимая часть β).

**Единицы.** СИ. Сетка в метрах, частота в герцах. Один источник констант:

```text
c  = 299792458          м/с
μ0 = 4π·10⁻⁷            Гн/м
ε0 = 1 / (μ0 c²)        Ф/м
η0 = μ0 c               Ом
k0 = 2π f / c           рад/м
ω  = 2π f               рад/с
```

Сейчас `LIGHT_SPEED` в `Auxiliary.hpp`, `SPEED_OF_LIGHT` в `PlanarLine.hpp` и
ручной `ε0 = 8.854187817e-12` в тесте TE10 задают k0 тремя путями. В
библиотеке остаётся один.

**Язык и сборка.** Заголовок `.hpp`, исходник `.cpp`, `#pragma once`.
Пространство имён повторяет каталог. Типы в `CamelCase`, данные в
`snake_case`, без суффикса `_` у полей. Геттер без приставки `Get`.
Листовой класс помечен `final`. CMake проекта выставляет C++20, стиль
репозитория описывает C++23. Эскизы ниже укладываются в C++20. Поднимать
стандарт ради решателя не требуется.

**Собственные значения.** `ParallelAssemble` вызывается после `Finalize`.
Для вещественной задачи без потерь `SlepcEigenSolver::GetEigenvector` с двумя
векторами в MFEM 4.9 портит память (`PlaceArray` / `ResetMemory` в комментарии
`PatternAnalysisMixed`). Пока эта версия MFEM стоит в сборке, мнимую часть
вещественного собственного вектора берут нулём, а не вторым вызовом.

---

## 2. Что уже есть: дубли и болевые точки

Весь портовый и полноволновой счёт лежит в тестовых заголовках. Отдельной
библиотеки нет. Каталоги `CoaxialWaveguide`, `TEMWaveguide` и `Coplanar` на
`master` пустые.

### 2.1. Одна и та же работа, записанная несколько раз

| Что повторяется | Где |
| --- | --- |
| Сборка nest, shift-invert SLEPc, выгрузка вектора длины 2N | `PatternAnalysisAll`, `PatternAnalysisBeta`, `PatternAnalysisMixed` в `src/test/RectangularWaveguide/Auxiliary.hpp` |
| Прямой решатель PETSc + MUMPS, блок `[Ar, −Ai; Ai, Ar]` | `SolveBlockSystem` и ещё раз внутри `SolveDriven3D` |
| Массовая система CG и восстановление Ht из закона Фарадея | `coupled_microstrip_modes.cpp` (`SolveMass`, `ReconstructMagneticField`, потолок 1000 итераций) и `PlanarLine.hpp` на ветке PR #1 (те же функции, потолок 2000) |
| Квадратура ∫ a·conj(b) dS | `ProjectOnPortMode`, `SurfaceInnerProductPort`, `SurfaceInnerProduct3D` |
| Цикл «мода порта → след на 3D → driven → проекция → CSV» | `rectangular_waveguide_te10.cpp`, `rectangular_waveguide_te10_sweep.cpp`, `part_filled_waveguide_sparam.cpp` |
| Выбор моды по близости β или kc² | `PickFundamentalMode`, `PickNearestBetaMode`, `PickNearestCutoffMode`, `SelectModes` в связанном микрополоске, цикл в `AnalyzeQuasiTem` |
| Константы c, μ0, k0 | `Auxiliary.hpp`, тест TE10, `PlanarLine.hpp` |

`initial_space` в `PatternAnalysisAll` не работает как тёплый старт: в начале
функции вектор удаляется, и проверка `!initial_space.empty()` стоит уже после
очистки.

### 2.2. Болевые точки, которые архитектура закрывает

**Три формулировки без общего результата.** `PatternAnalysisAll` ищет kc²
задачи rot rot на одном Неделеке и помечает всю границу как PEC.
Параметры `freq`, `epsilonr`, `tanloss`, `waveguide_width` в сборку не
входят: масса собирается с коэффициентом 1. `PatternAnalysisBeta` ищет
собственные значения (rot rot − k0²ε) x = −kz² ε x и возвращает sqrt(−λ).
`PatternAnalysisMixed` решает блочную задачу Неделека + H1 с λ = γ².
У трёх функций три разных смысла «числа на выходе», а структура
`PortModeResult` называет это поле `beta`.

**Лист γ.** На `master` `Build3DSystem` ставит на граничную массу −γ.
Вызовы TE10 передают `double beta`, и он становится комплексным числом
(β, 0), а не jβ. Ниже отсечки в развёртку попадает β = 0, то есть ABC
выключается. PR #2 оставляет коэффициент +γ, удаляет вещественную
перегрузку и вводит `TE10_gamma`. В архитектуре вещественный β не является
типом, который можно передать вместо γ.

**Две ABC под одним флагом.** `waveguide_abc == false` — масса с
коэффициентом γ. `waveguide_abc == true` — оператор OpenParEM
(1/γ)(rot_t rot_t − k0²ε). На одной TE-моде однородного волновода второй
оператор совпадает с первым, потому что (kc² − k0²) / γ = γ. На
неоднородном сечении и на высших модах это уже разные операторы. Флаг это
не сообщает.

**Нормировка не является мощностью.** SLEPc нормирует вектор степеней
свободы. На порядке 1 две такие нормы портов случайно близки, на порядке 2
|S21| уходит к 1.15 при уже верной фазе. PR #2 домножает моду на фазу
доминирующей декартовой компоненты и на 1/sqrt(∫|E|²). `PatternAnalysisMixed`
до этого делит только поперечный блок на γ и крутит фазу по наибольшей
компоненте Et. Деление спрятано внутри обёртки SLEPc. Отношение Z от общего
масштаба не зависит, абсолютные мощность и ток зависят. Для S-параметров и
для выгрузки полей масштаб должен назначаться одним явным шагом после
восстановления полей.

**Выбор моды выбрасывает запредельные.** `PickFundamentalMode` и
`PickNearestBetaMode` оставляют только пары с положительной вещественной
частью и малой мнимой. Для смешанной задачи вещественная часть sqrt(−λ) —
это β. Запредельная мода (γ = α, β = 0) таким отбором не проходит. Развёртка
через отсечку поэтому не может нести одну и ту же моду.

**Перенос на 3D привязан к порядку 1.** `ModeTo3D` и `ModeFrom3D` требуют
треугольник и три реберные степени свободы. Четырёхугольники `PlanarLine`
(порядок 2 и 3) и связанный микрополосок (порядок 4) так не переносятся.
Документ `WR90_s_params.md` описывает `ParSubMesh::Transfer`, код делает
геометрическое сопоставление рёбер с допуском 1e−12. Сечение строится
последовательной сеткой и заново режется в `ParMesh`. При нескольких рангах
владение гранями объёма и элементами сечения разъезжается. Тесты этого не
видят: они одноранговые.

**Возбуждение главным условием не видит отражение.** Driven-задача ставит
на ведущем порте Et = Einc как essential BC, ABC висит только на другом
порте. След полного поля на ведущей грани совпадает с навязанной модой,
поэтому проекция даёт Sii ≈ 0 по построению. Для пустого и для однородного
по z частично заполненного волновода физическое отражение и правда мало, и
тесты это проверяют. Для скачка сечения тот же путь не отличит настоящий
S11 от нуля. Раздел 6.1 `WR90_s_params.md` отвергает формулировку с
источником на обоих портах; измерение, на которое он опирается, сделано
для линии без неоднородности по z. Контракт полноволновой задачи ниже
разводит эти два режима.

**Импеданс разъехался по определениям.** Волновод считает Zpv = ½|V|² / P*
по вертикальному пути и по формуле мощности через |Et|², без H. Это верно
для TE с Ez = 0. Микрополосок и КПВ считают Zpi = 2P / |I|², P через
Et × Ht*, ток по контуру Ампера, сдвинутому с ребра нулевой толщины.
Связанный микрополосок интегрирует тот же ток по границе отверстия, то есть
по самому ребру, и различает синфазную и дифференциальную моды знаками двух
токов. Zvi нет нигде. Для TEM три определения совпадают, для TE и
квази-TEM — нет. Решатель не выбирает «настоящий» Z0. Он считает те
определения, для которых задана разметка.

**Слежения мод нет.** От частоты к частоте мода выбирается заново по
близости к аналитической догадке или по величине β/k0. Пересечение
дисперсионных кривых меняет ярлыки. У связанного микрополоска это пока не
проявляется, у развёртки с несколькими модами проявится.

**Разметка — целые числа с разным смыслом.** В волноводе 1 и 2 — порты, 3 —
стенка. В `PlanarLine` 1 и 2 — стороны полоски, 3 — экран. В связанном
микрополоске 24 и 25 — материалы, 1…8 — стороны двух проводников, 9 —
внешняя стенка. Решатель не может трактовать атрибут 1 как порт.

**Документы отстали от дерева.** `WR90_s_params.md` ссылается на
`src/test/eigen/Auxiliary.hpp` и `src/test/sparam/Auxiliary.hpp`. Этих
файлов нет. Скрипт `scripts/plot_propagation.py` рисует γ/k0 ниже отсечки
со знаком минус. В файле результата α хранится неотрицательным. Знак на
графике — только отображение и не должен попасть обратно в решатель.

---

## 3. Доменная модель

Решатель не читает сетку «как есть». На входе модель: сетка MFEM плюс
таблицы, которые дают атрибутам смысл. Целое число атрибута остаётся тем,
чем оно является в MFEM. Смысл живёт в таблицах.

Портовая задача и трёхмерная задача пользуются одним описанием материала,
стенки и терминала. Отличается только роль поверхности. У портового сечения
вся двумерная область — это порт, а его граница — стенки и контуры
проводников. У трёхмерной сетки порт — помеченная граница, и моды на неё
приходят уже посчитанными.

### 3.1. Сетка

Поле `mesh` — последовательная `mfem::Mesh` на входе фабрики. Решатель
работает с `ParMesh`. Для портового счёта, который потом стыкуется с гранью
объёма, сечение строится как подсетка этой грани (`ParSubMesh`), а не как
вторая независимая нарезка тех же вершин. Независимая сетка порта
допустима: перенос на объём тогда делается проекцией, а не копированием
степеней свободы (раздел 6).

Объёмные атрибуты сечения — материалы. Граничные атрибуты — стенки,
щели металла нулевой толщины и контуры отверстий толстого металла.
Атрибут 0 и атрибут, которого нет в таблице, — ошибка модели, а не «тихая»
PEC-стенка. Сейчас отсутствие записи невозможно: код ставит essential BC
на все граничные атрибуты сразу.

### 3.2. Схема описания

Схема ниже — контракт данных. Чем его читать в первой версии библиотеки,
вынесено в вопрос 1 раздела 10. В памяти решателя всегда структуры C++, не
текст.

```yaml
units: SI

frequency:
  # один из трёх способов: list_hz, либо start/stop/step, либо один hz
  hz: 2.0e9

materials:
  - attribute: 1
    name: substrate
    epsilon_r: 9.9
    mu_r: 1.0
    tan_delta: 0.0

boundaries:
  - attribute: 3
    name: shield
    kind: pec          # pec | pmc | port | impedance | open
  - attribute: 1
    name: strip_lower
    kind: pec
    conductor: strip
  - attribute: 2
    name: strip_upper
    kind: pec
    conductor: strip

conductors:
  - name: strip
    reference: shield

terminals:
  - name: signal
    conductor: strip
    voltage_path:
      - {x: 0.0, y: 0.000635}
      - {x: 0.0, y: 0.0}
    current_loop:
      shape: rectangle
      center: {x: 0.0, y: 0.000635}
      width: 0.0010
      height: 0.0004
      # петля лежит в диэлектрике, не на ребре полоски
```

Для трёхмерной модели добавляются порты. Сами моды в схему не записываются:
их приносит результат `PortSolver`.

```yaml
ports:
  - name: port1
    boundary_attribute: 1
    length_to_reference_m: 0.0   # 0 = опорная плоскость совпадает с гранью сетки
    excitation: [te10]           # какие моды этого порта возбуждать
```

Имена уникальны во всей модели. Атрибут уникален внутри одного семейства
(объём или граница), но одно и то же число может быть материалом 1 и
границей 1: у MFEM это разные массивы.

`kind` границы:

| kind | Смысл в E-формулировке |
| --- | --- |
| `pec` | n × E = 0, главное условие на след Неделека и на след H1 (Ez = 0 на стенке сечения) |
| `pmc` | однородное естественное условие для rot rot; граничный член не ставится |
| `port` | только у трёхмерной границы: модальное условие раздела 6, не главное условие на всё поле |
| `impedance` | поверхность с заданным Zs; точка расширения раздела 8 |
| `open` | PML или поглотитель; точка расширения, в первой версии отклоняется |

Проводник — эквипотенциальный PEC-контур: набор граничных атрибутов одного
проводника. Щель нулевой толщины даёт два атрибута (нижняя и верхняя
сторона), отверстие толстого металла — один замкнутый контур. Оба случая
уже есть: щель в `PlanarLine`, отверстия в связанном микрополоске.

Терминал связывает сигнальный проводник с опорным и задаёт путь напряжения.
Контур тока может быть задан ломаной, прямоугольником или флагом «по границе
проводника». Для щели нулевой толщины контур по границе сидит на особенности
поля порядка r^{−1/2}. По умолчанию для щели контур сдвигается в диэлектрик
на долю локального шага сетки. Закон Ампера не меняет ток, если между
старым и новым контуром нет другого проводника. Это уже сделано в
`AnalyzeQuasiTem` и является правилом, а не эвристикой теста. Для толстого
проводника интеграл по границе отверстия допустим, но угол отверстия всё
равно требует сгущения; сдвиг контура разрешён и там.

Волноводный путь напряжения — не терминал. У TE10 нет сигнального
проводника внутри сечения. Путь «x = 0, y от −b/2 до b/2» задаётся отдельным
`IntegrationPath` с именем. Zpv считается по таким путям. Zpi считается по
контурам терминалов. Определение, для которого путь не задан, в результате
отсутствует, а не возвращает ноль.

### 3.3. Материал

В первой версии материал кусочно-постоянный и изотропный:

```text
εc(ω) = ε0 εr (1 − j tanδ)
μc    = μ0 μr
```

Знак минус перед tanδ следует из e^{+jωt}: ток проводимости σE добавляет к
jωεE член, который выглядит как отрицательная мнимая проницаемость,
tanδ = σ / (ωε). Потери увеличивают α и оставляют мощность пассивной.

Модель материала — интерфейс с тремя запросами: проницаемость, проницаемость
магнитная, и признак зависимости от частоты. Кусочно-постоянная реализация
возвращает `PWConstCoefficient` (или комплексную пару коэффициентов, если
tanδ ≠ 0). Тензор, дисперсия Дебая и импеданс металла подставляются другой
реализацией, не веткой внутри сборки.

### 3.4. Частота

Задание частоты — одно из трёх: одно значение, список, равномерная сетка от
`start` до `stop` с шагом. Это обобщение `LinspaceFreqs`. Логарифмическая
сетка и адаптивный шаг по фазе не входят в первую версию.

Частота входит в задачу только через k0², через γ(k0) и через те материалы,
которые сами зависят от частоты. Как это кэшируется, сказано в разделе 4.5.

---

## 4. Абстракции ядра

Стиль репозитория просит изолированные абстракции и слой «интерфейс →
стандартная реализация → конкретный класс». Решатель следует этому.
Шаблоны по типу формулировки не используются: формулировка выбирается по
разметке уже во время запуска (полый волновод или неоднородное сечение), а
стоимость виртуального вызова не видна рядом со сборкой и SLEPc. Шаблонный
решатель размножил бы обвязку SLEPc и MUMPS на каждую пару «форма × метод».

Состав такой. `Solver` владеет формулировкой, стратегией решения и списком
постпроцессоров. Портовый и полноволновой решатели — две реализации
`Solver`. Общие куски (кэш матриц, комплексный MUMPS, выгрузка поля, лист γ)
не копируются в оба класса.

```mermaid
classDiagram
    direction LR

    class Solver {
        <<interface>>
        +Solve(frequency) void
        +Result() Result
    }

    class PortSolver
    class FullwaveSolver
    Solver <|-- PortSolver
    Solver <|-- FullwaveSolver

    class Formulation {
        <<interface>>
        +AssembleConstant() void
        +Assemble(frequency) void
        +DependsOnFrequency() bool
    }
    class PortCutoffFormulation
    class PortMixedFormulation
    class FullwaveCurlFormulation
    Formulation <|-- PortCutoffFormulation
    Formulation <|-- PortMixedFormulation
    Formulation <|-- FullwaveCurlFormulation

    class Strategy {
        <<interface>>
    }
    class SlepcShiftInvert
    class MumpsComplex
    Strategy <|-- SlepcShiftInvert
    Strategy <|-- MumpsComplex

    class PostProcessor {
        <<interface>>
        +Apply(spectrum) void
    }
    class FieldRecovery
    class ModeFilter
    class ModeTracker
    class Normalization
    class Impedance
    class Exporter
    PostProcessor <|-- FieldRecovery
    PostProcessor <|-- ModeFilter
    PostProcessor <|-- ModeTracker
    PostProcessor <|-- Normalization
    PostProcessor <|-- Impedance
    PostProcessor <|-- Exporter

    class Discretization
    class Model
    class OperatorCache
    class PortSpectrum
    class DrivenSolution

    PortSolver --> Model
    PortSolver --> Discretization
    PortSolver --> Formulation
    PortSolver --> SlepcShiftInvert
    PortSolver --> PostProcessor
    PortSolver --> PortSpectrum

    FullwaveSolver --> Model
    FullwaveSolver --> Discretization
    FullwaveSolver --> FullwaveCurlFormulation
    FullwaveSolver --> MumpsComplex
    FullwaveSolver --> PortSpectrum : читает моды
    FullwaveSolver --> DrivenSolution
```

### 4.1. Модель и дискретизация

Сигнатуры здесь и ниже — контракт, не реализация. Имена пространств имён
совпадают с каталогами из раздела 9.

```cpp
namespace femem::model
{

enum class BoundaryKind
{
    pec,
    pmc,
    port,
    impedance,
    open_boundary
};

enum class ModeKind
{
    tem,
    quasi_tem,
    te,
    tm,
    hybrid
};

struct MaterialLaw
{
    virtual ~MaterialLaw() = default;
    virtual int Attribute() const = 0;
    virtual std::string_view Name() const = 0;
    virtual bool DependsOnFrequency() const = 0;
    virtual std::complex<double> EpsilonRelative(double frequency) const = 0;
    virtual std::complex<double> MuRelative(double frequency) const = 0;
};

struct Conductor
{
    std::string name;
    std::vector<int> boundary_attributes;
    std::string reference;
};

struct Polyline
{
    std::vector<std::array<double, 3>> points;
};

struct Terminal
{
    std::string name;
    std::string conductor;
    Polyline voltage_path;
    Polyline current_loop;
};

struct IntegrationPath
{
    std::string name;
    Polyline path;
};

struct PortFace
{
    std::string name;
    int boundary_attribute = 0;
    double length_to_reference_m = 0.0;
    std::vector<std::string> excited_modes;
};

class Model
{
public:
    virtual ~Model() = default;
    virtual const mfem::Mesh &Mesh() const = 0;
    virtual const MaterialLaw &Material(int attribute) const = 0;
    virtual BoundaryKind Boundary(int attribute) const = 0;
    virtual const std::vector<Conductor> &Conductors() const = 0;
    virtual const std::vector<Terminal> &Terminals() const = 0;
    virtual const std::vector<IntegrationPath> &Paths() const = 0;
    virtual const std::vector<PortFace> &Ports() const = 0;
};

struct Frequency
{
    double hz = 0.0;
};

struct Sweep
{
    std::vector<Frequency> points;
};

} // namespace femem::model
```

```cpp
namespace femem::discretization
{

enum class SpaceKind
{
    nedelec,
    h1,
    product_nedelec_h1
};

class Discretization
{
public:
    Discretization(mfem::ParMesh &mesh, int order, SpaceKind kind);

    mfem::ParMesh &Mesh();
    mfem::ParFiniteElementSpace &Nedelec();
    mfem::ParFiniteElementSpace &H1();
    int Order() const;
    SpaceKind Kind() const;

private:
    // владеет коллекциями и пространствами; ParMesh не владеет
};

} // namespace femem::discretization
```

Порт: порядок p, Неделек размерности 2 для Et и H1 того же порядка для Ez.
Для формулировки отсечки на полом волноводе H1 не строится. Трёхмерная
задача: только Неделек размерности 3. Продольное поле там не отдельная
неизвестная.

Порядок и геометрия элемента не зашиты. Регрессия WR-90 идёт на тетраэдрах
порядка 1, микрополосок PR #1 — на четырёхугольниках порядка 2, КПВ —
порядка 3, связанный микрополосок — на треугольниках порядка 4.

### 4.2. Формулировка

Формулировка умеет два сборки. `AssembleConstant` строит матрицы, которые не
зависят от частоты: жёсткость rot rot и диффузию с коэффициентом 1/μr,
массу с формой εr, если она не зависит от частоты, градиентный блок G.
`Assemble(frequency)` складывает линейную комбинацию с k0(f)² и, если
материал дисперсионный, пересобирает только массу.

```cpp
namespace femem::formulation
{

class OperatorCache
{
public:
    bool Ready() const;

    // Частотно-независимые блоки. Пустой указатель — блока в этой
    // формулировке нет (у задачи отсечки нет G и Sz).
    const mfem::HypreParMatrix *Stiffness() const;
    const mfem::HypreParMatrix *MassEpsilon() const;
    const mfem::HypreParMatrix *MassMu() const;
    const mfem::HypreParMatrix *GradientCoupling() const;
    const mfem::HypreParMatrix *ScalarStiffness() const;
    const mfem::HypreParMatrix *ScalarMass() const;
};

class Formulation
{
public:
    virtual ~Formulation() = default;
    virtual void AssembleConstant() = 0;
    virtual void Assemble(model::Frequency frequency) = 0;
    virtual bool DependsOnFrequency() const = 0;
    virtual const OperatorCache &Cache() const = 0;
};

class PortCutoffFormulation final : public Formulation
{
public:
    // rot rot Et = kc² Et, масса с коэффициентом 1, только Неделек.
    // kc² — геометрическое собственное значение. Однородные εr и μr
    // в матрицу не входят: они стоят в алгебраической формуле γ(f).
    // Кусочный материал этим путём не считается.
};

class PortMixedFormulation final : public Formulation
{
public:
    // Блок из PatternAnalysisMixed:
    //   A = [ St - k0² Tε    0 ]
    //       [ 0               0 ]
    //   B = [ Tμ    G        ]
    //       [ Gᵀ   Sz - k0² Tz ]
    //   A x = λ B x,  x = (et, ez),  λ = γ².
    // PEC накладывается на уже собранные блоки, вместе со связями G.
};

class FullwaveCurlFormulation final : public Formulation
{
public:
    // Объём: rot(1/μ rot E) - k0² ε E.
    // Граница порта заполняется отдельно, из PortBoundaryTerm,
    // а не внутри этой сборки: набор мод и лист γ известны из PortSpectrum.
};

} // namespace femem::formulation
```

Смешанная задача — универсальный путь. Он покрывает полый волновод, частичное
заполнение, TEM, квази-TEM, толстый и тонкий металл. Задача на kc² остаётся
вторым путём для однородного волновода без потерь: одно разложение на всю
развёртку, γ(f) считается алгебраически. Её сохранение нужно ещё и потому,
что регрессия WR-90 проверяет именно kc², а не только β.

У задачи отсечки на однородном заполнении без потерь

```text
kc² = λ                         геометрическое, от частоты не зависит
γ(f) = OutgoingFromCutoff(k0(f), kc², εr, μr)
```

При εr = μr = 1 это сегодняшняя `TE10_gamma`. Множитель εr внутри массы
сделал бы λ частотно-зависимым и сломал бы одно разложение на всю развёртку.

```cpp
namespace femem::result
{

// Лист исходящей волны. Вещественный β сюда не входит:
// наружу всегда комплексное γ.
inline std::complex<double> OutgoingFromCutoff
(
    double k0,
    double kc2,
    double epsilon_r = 1.0,
    double mu_r = 1.0
)
{
    const double gap = k0 * k0 * epsilon_r * mu_r - kc2;
    if (gap >= 0.0)
    {
        return {0.0, std::sqrt(gap)};          // jβ
    }
    return {std::sqrt(-gap), 0.0};             // +α
}

// λ — собственное значение смешанной задачи, λ = γ².
// Главная ветвь квадратного корня уже даёт Re γ ≥ 0;
// при Re γ = 0 оставляется Im γ ≥ 0.
inline std::complex<double> OutgoingGamma(std::complex<double> lambda);

} // namespace femem::result
```

`std::sqrt` от отрицательного вещественного числа не вызывается. Ветка
записывается явно, как в `TE10_gamma` после PR #2.

Восстановление физического поля из собственного вектора (et, ez):

```text
Et = et
Ez = γ ez
```

Именно такая подстановка согласована с блоком B: член λ G ez равен
γ ∇Ez только при Ez = γ ez. Текущий `PatternAnalysisMixed` делит на γ только
поперечный блок и оставляет ez как есть, а закон Фарадея снова умножает
поперечный член на γ. Относительно физического поля это общий множитель 1/γ
на Et, Ez и Ht. Форма моды, отношение Ez/Et и любой импеданс совпадают.
Абсолютная мощность — нет. Поэтому деление убирается из обёртки SLEPc.
Масштаб назначает нормировка. Пока регрессия не подтвердит отношение Ez/Et
на моде с ненулевым Ez (раздел 7), первый шаг миграции может включать
политику `LegacyScale`, которая повторяет сегодняшнее деление и тем самым
сохраняет старые GridFunction побитово. Политика не является умолчанием
после этой проверки.

Знак блока G берётся из работающего `PatternAnalysisMixed` и фиксируется
тестом моды с ненулевым Ez. На квази-TEM, где Ez мало, неверный знак G почти
не двигает Zpi.

### 4.3. Стратегия решения

```cpp
namespace femem::solver
{

struct EigenRequest
{
    int modes = 1;
    int buffer = 5;
    double target = 0.0;          // σ для shift-invert
    bool smallest_real = false;   // доминантная мода смешанной задачи при неизвестном β
};

struct EigenPair
{
    std::complex<double> lambda;
    // Вектор в раскладке true DOF. Для комплексного блока — вещественная
    // и мнимая половины. Владение у результата, не у SLEPc.
};

class Strategy
{
public:
    virtual ~Strategy() = default;
};

class SlepcShiftInvert final : public Strategy
{
public:
    std::vector<EigenPair> Solve
    (
        const formulation::Formulation &form,
        const EigenRequest &request
    ) const;
};

struct LinearSystem
{
    // Эрмитов блок MFEM: Ar + j Ai, правая часть той же раскладки.
};

class MumpsComplex final : public Strategy
{
public:
    void Solve
    (
        const LinearSystem &system,
        mfem::Vector &real,
        mfem::Vector &imag
    ) const;
};

} // namespace femem::solver
```

Для смешанной задачи цель shift-invert — σ = −β_guess², отбор
`TARGET_REAL`. Если догадки β нет, берётся `SMALLEST_REAL`: у
распространяющейся моды λ = −β², и наименьшее вещественное значение — мода
с наибольшим β. Оба режима уже есть в `PatternAnalysisMixed` и остаются.

Для задачи отсечки цель — ожидаемое kc². Нулевые значения градиентного ядра
отбрасывает фильтр, а не сдвиг.

Линейная стратегия по умолчанию — `KSPPREONLY` + `PCLU` + `MATSOLVERMUMPS`,
как в `SolveDriven3D`. Итерационный решатель — другая реализация `Strategy`.
В первой версии её нет: для неё нужен предобуславливатель комплексной
системы, которого в тестах нет.

Число `buffer` остаётся параметром запроса. SLEPc запрашивает `modes + buffer`
пар, фильтр оставляет физические.

### 4.4. Результат

Один тип моды обслуживает и порт, и последующее возбуждение. Поля хранятся
парой `ParGridFunction` (вещественная и мнимая части), потому что весь
текущий стек так и делает. Обёртка над парой не даёт MFEM-у комплексную
функцию, которой у него в этом коде нет.

```cpp
namespace femem::result
{

struct ComplexField
{
    std::unique_ptr<mfem::ParGridFunction> real;
    std::unique_ptr<mfem::ParGridFunction> imag;
};

struct TerminalValue
{
    std::string terminal;
    std::complex<double> voltage;
    std::complex<double> current;
};

struct ImpedanceValue
{
    std::complex<double> pi;
    std::complex<double> pv;
    std::complex<double> vi;
    bool has_pi = false;
    bool has_pv = false;
    bool has_vi = false;
};

enum class NormalizationKind
{
    none,
    field_l2,     // ∫ |Et|² dS = 1, как PR #2
    power         // P = 1 для распространяющейся моды
};

struct PortMode
{
    int index = -1;
    std::complex<double> gamma;          // исходящий лист, α + jβ
    double kc2 = 0.0;                    // заполнено у формулировки отсечки
    model::ModeKind kind = model::ModeKind::hybrid;
    bool propagating = false;
    NormalizationKind normalization = NormalizationKind::none;
    double residual = 0.0;

    ComplexField electric_t;
    ComplexField electric_z;
    ComplexField magnetic_t;
    ComplexField magnetic_z;

    std::complex<double> power;
    std::vector<TerminalValue> terminals;
    ImpedanceValue impedance;
};

struct PortSpectrum
{
    model::Frequency frequency;
    int order = 0;
    std::string formulation;             // "cutoff" или "mixed"
    std::vector<PortMode> modes;
};

struct DrivenSolution
{
    model::Frequency frequency;
    std::string excited_port;
    std::string excited_mode;
    ComplexField electric;
};

struct Scattering
{
    model::Frequency frequency;
    std::vector<std::string> ports;
    std::vector<std::string> modes;
    // S[row, col] в порядке ports × modes, амплитуды на опорных плоскостях
    std::vector<std::complex<double>> matrix;
};

class Result
{
public:
    const PortSpectrum *Spectrum() const;
    const DrivenSolution *Driven() const;
    const Scattering *S() const;
};

} // namespace femem::result
```

`PortSpectrum` — единственный объект, который `FullwaveSolver` принимает от
порта. Ему достаточно γ, вида нормировки, полей Et (и H, когда извлечение S
идёт по мощности) и привязки к грани. Продольные поля нужны импедансу и
выгрузке, для первого порядка ABC на одной TE-моде они не обязательны.

### 4.5. Куда входит частота

| Кусок | Зависит от частоты | Что делать на развёртке |
| --- | --- | --- |
| Жёсткость rot rot, диффузия, G, масса с постоянным εr и μr | нет | собрать один раз |
| Множитель k0² перед массой ε | да, множитель | пересобрать комбинацию, не элементы |
| εc(ω), Zs(ω) металла, PML | да, форма коэффициента | пересобрать затронутую массу или границу |
| Цель SLEPc σ(β_guess) | да | только параметр решателя |
| γ из kc² | да, алгебра | без пересборки и без повторного SLEPc |
| Смешанная задача | да, k0² внутри A и B | комбинация из кэша на каждой частоте |
| Фаза, нормировка, Z, слежение | да | постпроцессоры на каждой частоте |

Полый волновод на задаче отсечки решается один раз на всю развёртку.
Смешанная задача пересобирает комбинацию на каждой частоте из пяти
постоянных блоков (`St`, `Tε`, `Tμ`, `G`, `Sz`, `Tz`). Сегодня
`PatternAnalysisAll` вызывается внутри частотного цикла теста WR-90, хотя
kc² от частоты не зависит.

Признак `MaterialLaw::DependsOnFrequency()` решает, можно ли кэшировать
массу. Постоянный tanδ в εc = εr(1 − j tanδ) от частоты не зависит, кэш
остаётся верным. Импеданс скин-слоя зависит от частоты как sqrt(ω), и
граничная матрица на металле в кэш постоянных блоков не кладётся.

### 4.6. Постпроцессоры и общий решатель

Постпроцессор меняет `PortSpectrum` по месту. Порядок фиксирован, потому что
нормировка до восстановления H или импеданс до нормировки дают другой
масштаб.

```cpp
namespace femem::post
{

class PostProcessor
{
public:
    virtual ~PostProcessor() = default;
    virtual void Apply(result::PortSpectrum &spectrum) const = 0;
};

class FieldRecovery final : public PostProcessor
{
public:
    // (et, ez, λ) → физические Et, Ez = γ ez, затем Ht и Hz из Фарадея.
    // Массовая система для Ht — одна на спектр, не одна на моду:
    // правые части разные, матрица ωμ одна.
};

class ModeFilter final : public PostProcessor
{
public:
    explicit ModeFilter(ModeFilterOptions options);
};

class ModeTracker final : public PostProcessor
{
public:
    // Сопоставляет моды с предыдущей частотой. Для первой частоты — пусто.
    void Apply(result::PortSpectrum &spectrum) const override;
    void SetPrevious(const result::PortSpectrum &previous);
};

class Normalization final : public PostProcessor
{
public:
    explicit Normalization(result::NormalizationKind kind);
};

class Impedance final : public PostProcessor
{
public:
    // Считает PI, PV, VI по тем терминалам и путям, которые есть в модели.
};

class Exporter final : public PostProcessor
{
public:
    // .gf, ParaView, CSV. Набор колонок выбирается профилем, чтобы старые
    // скрипты plot_sparam.py и plot_propagation.py читали прежние имена.
};

} // namespace femem::post
```

```cpp
namespace femem::solver
{

class Solver
{
public:
    virtual ~Solver() = default;
    virtual void Solve(model::Frequency frequency) = 0;
    virtual const result::Result &Result() const = 0;
};

class PortSolver final : public Solver
{
public:
    PortSolver
    (
        const model::Model &model,
        discretization::Discretization &space,
        std::unique_ptr<formulation::Formulation> form,
        std::unique_ptr<SlepcShiftInvert> eigen,
        std::vector<std::unique_ptr<post::PostProcessor>> post
    );

    void Solve(model::Frequency frequency) override;
    void Solve(const model::Sweep &sweep);
    const result::Result &Result() const override;
    const result::PortSpectrum &Spectrum() const;
};

class FullwaveSolver final : public Solver
{
public:
    FullwaveSolver
    (
        const model::Model &model,
        discretization::Discretization &space,
        std::unique_ptr<formulation::FullwaveCurlFormulation> form,
        std::unique_ptr<MumpsComplex> linear,
        const std::vector<result::PortSpectrum> &ports
    );

    void Solve(model::Frequency frequency) override;
    const result::Result &Result() const override;
};

} // namespace femem::solver
```

`FullwaveSolver` показан полностью, чтобы контракт портов был проверяемым.
Его реализация не входит в этот проект. `PortSolver::Solve(Sweep)` гоняет
частоты по порядку и передаёт предыдущий спектр в `ModeTracker`.

Почему состав, а не наследование постпроцессоров решателем: набор
обработки зависит от запроса (волноводу не нужен контур Ампера, развёртке
нужен трекер, одиночной частоте — нет). Наследование под каждую комбинацию
дало бы семейство классов без новой физики.

---

## 5. Конвейер PortSolver

```mermaid
sequenceDiagram
    participant Caller
    participant Port as PortSolver
    participant Disc as Discretization
    participant Form as Formulation
    participant Eigen as SlepcShiftInvert
    participant Post as PostProcessors

    Caller->>Port: Solve(frequency)
    Port->>Disc: пространства ND и H1 порядка p
    Port->>Form: AssembleConstant() при первом вызове
    Port->>Form: Assemble(frequency) из кэша
    Form->>Eigen: A x = λ B x, цель σ
    Eigen-->>Port: сырые пары (λ, вектор)
    Post->>Post: лист γ и физические поля
    Post->>Post: фильтр, класс моды
    Post->>Post: слежение с прошлой частоты
    Post->>Post: нормировка
    Post->>Post: импеданс и выгрузка
    Post-->>Caller: PortSpectrum
```

### 5.1. Сетка и пространства

1. Проверить модель: каждый объёмный атрибут есть в материалах, каждый
   граничный — в таблице границ, имена проводников и терминалов связаны.
2. Построить `ParMesh`. Если порт является гранью уже распределённого
   объёма, сечение берётся подсеткой этой грани, чтобы владение элементов
   совпало с объёмом.
3. Пометить главные степени свободы: `pec` на Неделеке (n × Et = 0) и на
   H1 (Ez = 0). `pmc` в список главных не входит.
4. Создать пространства. Смешанная задача — оба. Задача отсечки — только
   Неделек.

### 5.2. Сборка

Постоянные блоки собираются один раз. На частоте собирается комбинация.

Для смешанной задачи PEC накладывается после сложения блоков.
`MatZeroRowsColumns` проходит и по диагональным блокам, и по G, Gᵀ.
Диагональ исключённых строк B равна 1/k0², как в текущем коде: искусственное
собственное значение таких строк равно нулю и отбрасывается фильтром вместе
с градиентным ядром. Ставить главное условие до сборки нельзя: связи G
останутся.

Потеря (tanδ ≠ 0) делает блоки комплексными. Тогда nest собирается из
вещественной и мнимой частей по соглашению `HERMITIAN`, а не из двух
одинаковых вещественных копий. Сегодняшние `PatternAnalysisAll` и
`PatternAnalysisBeta` кладут в мнимые блоки `NULL`. Для задачи без потерь
это верно и остаётся быстрым путём. Для задачи с потерями это уже неверно,
поэтому путь с потерями идёт в комплексные блоки сразу, а не «добавлением
мнимости потом».

### 5.3. Собственная задача

Запрос SLEPc берёт `modes + buffer` пар около цели. После решения у каждой
пары считается невязка

```text
‖A x − λ B x‖ / ‖B x‖.
```

Пара с невязкой выше допуска отбрасывается. Допуск — параметр фильтра,
стартовое значение 1e−8 относительно нормы. Собственный вектор SLEPc больше
нигде не нормируется и не делится на γ.

### 5.4. Лист, паразитные моды, класс

Для каждой сырой пары:

1. γ = `OutgoingGamma(λ)` для смешанной задачи или `OutgoingFromCutoff`
   для задачи отсечки. Дальше по конвейеру ходит только γ исходящего листа.
2. Отбросить пару, у которой поле сосредоточено на исключённых степенях
   свободы, и пару с λ ≈ 0, если внутреннее поле — градиент (ядро rot).
   Порог «около нуля» задаётся относительно k0², а не абсолютным числом
   0.01·kc², как сейчас в `PickNearestCutoffMode`: тот порог привязан к
   одной моде WR-90.
3. Не отбрасывать λ ≈ 0, если в сечении есть хотя бы два проводника и
   поперечное поле даёт ненулевой ток или ненулевое напряжение. Это TEM:
   у него kc = 0, и для старого отбора он выглядит как паразитная мода.
4. Пометить `propagating`, если α < α_switch · max(|β|, k0), иначе мода
   запредельная и остаётся в спектре, когда запрос просит моды ниже
   отсечки. Класс моды при этом не меняется: TE10 ниже отсечки остаётся TE.
   Стартовое значение α_switch — 0.1, это сегодняшний порог
   `im > 0.1 · re`, только он больше не удаляет моду молча.
5. Классифицировать по энергиям компонент после восстановления полей:
   - TEM: Ez и Hz малы относительно Et, в сечении не меньше двух
     проводников, β/k0 близок к показателю однородного заполнения;
   - квази-TEM: Ez мало относительно Et, заполнение неоднородно;
   - TE: Ez мало, Hz нет;
   - TM: Hz мало, Ez нет;
   - hybrid: обе продольные компоненты заметны.
   Пороги «мало» — доли энергии, параметры фильтра. На TE10 они проверяются
   тем, что класс равен TE и Ez проходит порог.

Дубликат из вещественного блока 2×2 (одна и та же мода, скопированная во
вторую половину, когда Ai = 0) снимается сравнением полей: если
|⟨Ei, Ej⟩| / (‖Ei‖ ‖Ej‖) > 1 − δ и γ совпали, остаётся одна пара.

### 5.5. Слежение на развёртке

На первой частоте моды сортируются по убыванию β, запредельные — по
возрастанию α. На следующей частоте строится матрица перекрытия
физических полей

```text
Cij = |⟨Et,i(fₙ), Et,j(fₙ₊₁)⟩| / (‖Et,i‖ ‖Et,j‖)
```

и назначается взаимно однозначно. При равных перекрытиях предпочтение у
пары с меньшим |βi − βj|. Сортировка только по β/k0, как в связанном
микрополоске, для одной картинки верна и для пересечения кривых — нет.
Трекер заменяет её, когда точек частоты больше одной.

Вырожденное подпространство (несколько мод с |βi − βj| / |β| ниже допуска и
с заметным перекрытием) трекер переносит целиком. Внутри подпространства
моды ортогонализуются по мощности

```text
Pij = ½ ∫ (Et,i × Ht,j*) · n dS
```

методом Грама–Шмидта. Для многопроводной линии после ортогонализации
подпространство поворачивается так, чтобы матрица токов терминалов стала
максимально диагональной по модулю. Синфазная и дифференциальная моды
связанного микрополоска — этот поворот для двух проводников: токи одного
знака и токи противоположных знаков. Соотношения Zeven = 2 Zcommon и
Zodd = Zdiff / 2 остаются определением поворота, а не отдельным решателем.

Индекс моды в `PortMode` после трекера стабилен по частоте. Индекс SLEPc
внутрь результата не кладётся: он от частоты к частоте ничего не значит.

### 5.6. Восстановление H и нормировка

Ht восстанавливается один раз, общей функцией, из закона Фарадея в
дискретном виде, который уже совпал с эталоном Zpi:

```text
j ω μ Ht = ẑ × ∇Et Ez + γ ẑ × Et
```

Матрица массы ωμ собирается один раз на частоту. Мнимая единица даёт
множитель −j после решения вещественных систем, как в текущем
`ReconstructMagneticField`. Hz для TE/TM восстанавливается той же схемой из
закона Ампера, когда запрошена классификация или выгрузка. Для Zpi, Zpv и
Zvi достаточно Ht.

Фаза назначается до масштаба, одним правилом на все порты, иначе arg(S21)
прыгает на π:

1. Если у моды есть путь напряжения, фаза выбирается так, чтобы напряжение
   первого пути было вещественным и положительным.
2. Иначе — чтобы доминирующая декартова компонента ∫ Et dS была
   вещественной и положительной. Это `AlignPortModePhase` из PR #2, и для
   TE10 оно совпадает с положительным Ey.

Масштаб, один из двух, задаётся в запросе:

| Вид | Когда | Что делает |
| --- | --- | --- |
| `power` | распространяющаяся мода с Re P > 0 | домножает поле так, чтобы P = +1 |
| `field_l2` | запредельная мода, или явный запрос регрессии | ∫ \|Et\|² dS = 1 |

P — комплексная продольная мощность

```text
P = ½ ∫ (Et × Ht*) · n dS.
```

Единичная мощность означает P = 1 в этой записи, где множитель ½ уже
входит в определение. Тогда Zpi = 2 / |I|² и Zpv = |V|² / 2. Для линии без
потерь мнимая часть P после правильной фазы лежит на уровне невязки.

Запредельную моду нельзя нормировать на P = 1: у неё P почти мнимая.
Регрессия |S| из PR #2 использует `field_l2` и L2-проекцию. Умолчание
нового решателя для распространяющейся моды — `power`. На одной TE-моде
пустого волновода оба определения S совпадают в пределах уже принятого
окна |S21| − 1, если проекция согласована с нормировкой (раздел 6). Это
проверка, а не допущение.

### 5.7. Импеданс

Определения, общие для одной моды:

```text
V = ∫_путь Et · dl
I = ∮_контур Ht · dl
P = ½ ∫ (Et × Ht*) · n dS

Zpi = 2 P / |I|²
Zpv = ½ |V|² / conj(P)
Zvi = V / I
```

Множители согласованы с `WR90_port_modes_theory.md` и с `PlanarLine.hpp`.
Для вещественного Z и согласованных V, I выполняется P = ½ V conj(I), и все
три числа равны. Для TE10 они не равны: тест проверяет именно
Zpv = (2b/a) Zte, а не волновое сопротивление Zte = ωμ / β.

Интеграл пути считается квадратурой конечного элемента по отрезкам ломаной,
а не выборкой `FindPoints` с трапецией по 201 точке и чтением только
компоненты Ey. Для TE10 путь вертикальный, Et = Ey ŷ, и оба интеграла
обязаны сойтись. Старая выборка остаётся только как контрольный оракул на
время миграции.

Контур тока, проходящий по границе элемента, считается граничной
квадратурой Неделека, как в связанном микрополоске. Контур, проходящий
внутри элементов, считается по точкам Гаусса на отрезке с поиском элемента.
Прямоугольная петля `PlanarLine` относится ко второму случаю. Сдвиг петли с
ребра задаётся в терминале. Решатель проверяет, что каждый отрезок петли
лежит в материале, а не на PEC-щели, и что петля охватывает ровно один
сигнальный проводник.

Для N сигнальных терминалов и N независимых мод собираются матрицы V и I
(строка — терминал, столбец — мода). Матричный VI-импеданс

```text
Zvi = V I⁻¹
```

существует, когда I не вырождена. Скалярные Zpi и Zpv остаются у каждой
моды отдельно: это импеданс моды, а не матрица линии. Путаница этих двух
объектов как раз даёт расхождение Zeven и Zcommon в документации
связанного микрополоска. В результате они лежат в разных полях.

### 5.8. Что сознательно не делает портовый решатель

Он не ставит ABC, не считает S и не переносит поле на объём. На выходе
`PortSpectrum`. Связь с объёмом — следующий раздел.

---

## 6. Контракт порта и полноволновой задачи

```mermaid
flowchart LR
    subgraph port [PortSolver]
        Mesh2D[Сечение и разметка]
        Eigen[Собственная задача]
        Spec[PortSpectrum]
        Mesh2D --> Eigen --> Spec
    end

    subgraph map [Перенос]
        Sub[Подсетка грани]
        Proj[L2-проекция следа]
    end

    subgraph full [FullwaveSolver]
        Term[Граничный член +γ]
        Drive[Возбуждение моды]
        Solve3D[Система 3D]
        S[S на опорной плоскости]
        Term --> Solve3D
        Drive --> Solve3D --> S
    end

    Spec --> Sub
    Spec --> Proj
    Sub --> Term
    Proj --> Term
    Sub --> Drive
    Proj --> Drive
```

### 6.1. Что передаётся

`FullwaveSolver` получает по одному `PortSpectrum` на каждую грань с
`kind: port`, на той же частоте. Проверяется совпадение частоты, порядка
пространства и смысла нормировки. Смешивать в одной системе моду с
нормировкой `power` и моду с нормировкой `field_l2` нельзя: столбцы S
тогда имеют разный масштаб.

Вместе со спектром передаётся привязка к грани:

```cpp
namespace femem::transfer
{

struct PortBinding
{
    std::string port_name;
    int boundary_attribute = 0;
    const result::PortSpectrum *spectrum = nullptr;
    double length_to_reference_m = 0.0;
};

class PortTrace
{
public:
    virtual ~PortTrace() = default;

    // След моды в трёхмерном пространстве Неделека.
    // Вне грани порта поле равно нулю.
    virtual result::ComplexField Lift
    (
        const result::PortMode &mode,
        mfem::ParFiniteElementSpace &volume
    ) const = 0;
};

class SubmeshTrace final : public PortTrace
{
public:
    // Грань объёма и сечение — одна подсетка. Копирование степеней
    // свободы, порядок p любой. Заменяет ModeTo3D.
};

class ProjectionTrace final : public PortTrace
{
public:
    // Сечение нарезано отдельно. Проекция касательного следа
    // в массовом скалярном произведении грани.
};

} // namespace femem::transfer
```

`SubmeshTrace` — путь регрессии волновода и любой задачи, где сечение
извлечено из грани. `ProjectionTrace` — путь планарной сетки со сгущением,
которую нельзя поточечно совместить с тетраэдрами объёма. Геометрический
перебор трёх рёбер удаляется, когда подсетка покрывает порядок 1: числа
TE10 не должны измениться, и это отдельная проверка на совпадение
∫|E|² до и после переноса.

### 6.2. Граничный член

На каждой портной грани исходящая волна удовлетворяет

```text
n × rot E = γ E_t,    E ~ e^{−γ s},
```

s — внешняя нормаль. Один и тот же +γ стоит на порте z = −L/2 и на порте
z = +L/2. Переворачивать знак «потому что нормаль смотрит против оси z» не
нужно: s уже направлен по внешней нормали. Для порта 1 волна, уходящая из
области, в координате z выглядит как e^{+γ z}.

В собранной системе MFEM этому соответствует граничная масса с
коэффициентом +γ. Коэффициент −γ — входящий лист.

Три реализации граничного члена, явные, без логического флага:

| Класс | Оператор на грани | Когда точен |
| --- | --- | --- |
| `FirstOrderTerm` | масса с +γ одной моды | одна мода; высшие отражаются |
| `TransverseOperatorTerm` | (1/γ)(rot_t rot_t − k0²ε) | одна мода однородного заполнения; на ней совпадает с первым |
| `ModalTerm` | Σ_m γ_m Pm, Pm — проектор на моду m | все моды, которые вошли в сумму |

`FirstOrderTerm` воспроизводит WR-90 после PR #2. `TransverseOperatorTerm`
воспроизводит путь `waveguide_abc` и на одной TE-моде обязан дать те же S в
пределах окна теста. `ModalTerm` — целевой член для нескольких мод и для
неоднородного сечения. Он не входит в первую реализацию портового решателя,
но тип граничного члена в контракте есть, чтобы полноволновой решатель не
получил снова один булев флаг.

### 6.3. Возбуждение

Два режима. Оба выражаются через один и тот же граничный член. Матрица
объёма от номера ведущего порта не зависит.

**Режим essential, только для регрессии однородной по z линии.** На ведущей
грани полное поле равно падающей моде, на остальных портах стоит исходящий
член, на PEC — главное условие. Sii на ведущей грани получается вычитанием
единицы из проекции. Для пустого WR-90 это даёт S11 ≈ 0 и S21 ≈ e^{−γ L}.
Режим сохраняется, пока тесты TE10 и частично заполненного волновода
сравниваются с текущими числами. Новые задачи с неоднородностью по z его не
используют.

**Режим модального источника, целевой.** На каждой портной грани стоит
исходящий член для полного поля. Падающая мода одной грани даёт правую
часть. Падающая волна идёт против внешней нормали, её зависимость e^{+γ s},
и для неё n × rot Einc = −γ Einc. Подстановка полного поля
E = Einc + Eout в исходящее условие оставляет источник

```text
n × rot E − γ E = −2 γ Einc
```

на ведущей моде и однородное исходящее условие на остальных модах и
портах. В слабой форме, с тем знаком, который уже проверен тестом, объёмная
система та же, а в правую часть входит 2γ ∫ v · Einc dS. Матрица
факторизуется один раз на частоту. Столбцы S отличаются правой частью.

Этот режим видит ненулевой S11. Essential-режим его не видит. Переключение
регрессии TE10 на модальный источник допустимо только вместе с проверкой,
что на пустом волноводе S не ушёл из окна PR #2. Ожидание для пустой линии:
числа совпадают, потому что физическое отражение мало. Расхождение сверх
окна означает ошибку знака источника, а не «новое определение S».

### 6.4. Извлечение S и опорная плоскость

Амплитуды согласованы с нормировкой.

Для `field_l2` и одной моды на порт, как в текущих тестах:

```text
a = ⟨E, Emode⟩ / ⟨Emode, Emode⟩
Sii = a − 1          только в essential-режиме
Sji = a              на неведущем порте
```

Для `power` и модального источника амплитуда уходящей волны — коэффициент
разложения по мощности, и делить на норму моды не нужно, если P = 1 и моды
ортогональны по Pij. Падающая амплитуда ведущей моды равна 1 по построению
источника.

Опорная плоскость по умолчанию совпадает с гранью сетки
(`length_to_reference_m = 0`). Тогда у пустого WR-90 длины L фаза S21 равна
−βL. Это число, которое проверяет PR #2.

Сдвиг опорной плоскости внутрь области на расстояние d (к устройству, вдоль
внутренней нормали) для одной моды

```text
Sref,ij = Sface,ij · exp(γi di) · exp(γj dj).
```

Проверка формулы на пустой линии: d1 + d2 = L даёт S21 → 1. Знак
противоположный убрал бы физическую фазу не туда и разошёлся бы с уже
принятым −βL при d = 0. Деэмбеддинг не меняет γ и не пересобирает матрицу.

Ниже отсечки тот же множитель равен e^{α d}. |S21| пустого волновода на
грани близок к e^{−α L}. После переноса опорных плоскостей на всю длину он
близок к 1 и для запредельной моды тоже: затухание отнесено к подводящим
отрезкам. Путать это с «мода стала распространяющейся» нельзя. В результате
рядом с S хранится d, при котором он посчитан.

### 6.5. Что полноволновой решатель не пересчитывает

Он не решает собственную задачу на грани и не выбирает лист γ заново. Если
для модального члена не хватает мод, это ошибка входного спектра, а не
повод вызвать SLEPc из трёхмерного кода. Портовый спектр на этой частоте
либо принят целиком, либо отвергнут.

---

## 7. Проверка

Существующие тесты становятся регрессией библиотеки. Допуски не
расширяются. Где сегодняшний тест заведомо не дотягивает до эталона из-за
грубой сетки, это записано отдельно: библиотека обязана воспроизвести
сегодняшнее число, а сходимость к аналитике проверяется другим запуском с
измельчением.

### 7.1. Случаи

| Случай | Откуда | Что считается эталоном | Допуск, уже принятый |
| --- | --- | --- | --- |
| WR-90, пять мод TE, kc² | `complex_eigenvalues_wr90_lossless` | (mπ/a)² + (nπ/b)² | относительная ошибка kc² < 1e−5 |
| WR-90 TE10, Zpv | там же, теория, формула (2b/a) Zte | Re Zpv, Im Zpv | 5e−2 и 1e−6 |
| WR-90 TE10, 10 ГГц, L = 40 мм | `rectangular_waveguide_te10`, PR #2 | \|S11\| < 0.05, 0.95 < \|S21\| < 1.05, мощность ±0.05, фаза −βL | окно PR #2: \|S21\| = 0.999978, ошибка фазы 0.0059 рад на h = 2 мм, порядок 1 |
| Развёртка 4–15 ГГц, шаг 0.25 ГГц | `rectangular_waveguide_te10_sweep`, PR #2 | пассивность, фаза −βL там, где листы различимы, \|S21\| ≈ e^{−α L} ниже отсечки | max \|S\| = 1.01885, ниже отсечки 0.01308 против 0.0128 |
| Частично заполненный, воздух | `part_filled_waveguide_sparam` | совпадение с CSV развёртки | 0.05 |
| Частично заполненный, εr = {2.45, 1} | там же | β/k0 Хэррингтона; \|S\| и фаза OpenParEM3D на 9 и 11 ГГц | окна теста: 0.15 по \|S11\|, 0.08 по \|S21\|, 20° по фазе |
| Микрополосок | PR #1, `PlanarLine` | Hammerstad–Jensen Z0, Kirschning–Jansen εeff | 2%; фактически около 0.3% и 0.05% |
| КПВ, тонкий металл | PR #1 | Veyres–Fouad Hanna / Simons | 2%; фактически около 1% |
| Связанный микрополосок, толстый металл | `coupled_microstrip_modes` на `master` | OpenParEM: neff 2.94184 и 2.82348, Zpi 25.28 и 85.13 Ом | на грубой сетке тест сам получает около 29.4 и 99.1 Ом; воспроизвести это число и отдельно показать сходимость при измельчении |
| Коаксиал TEM | новый, каталог `CoaxialWaveguide` пуст | β = k0 sqrt(εr), Z = (η / 2π) ln(b/a) | предложено 1% по Z и 1e−3 относительно по β на сгущённой сетке; владелец подтверждает в вопросе 4 |

Удаление `coupled_microstrip_modes` в PR #1 не отменяет этот эталон.
Универсальный решатель покрывает и его (два толстых проводника, синфазная и
дифференциальная моды), и одиночный микрополосок со щелью, и КПВ.

Коаксиал — первая проверка, где три импеданса обязаны совпасть: TEM,
однородное заполнение, один сигнальный проводник и экран. Расхождение
Zpi, Zpv и Zvi сверх допуска означает несовместимость множителей ½, а не
особенность квази-TEM.

Дополнительный замок на отношение Ez/Et — мода TM11 прямоугольного
волновода или ТМ-мода частично заполненного волновода, с аналитическим
профилем Ez. Пока такой проверки нет, общий множитель 1/γ в старом коде не
отличим от физического масштаба. После нормировки на мощность множитель
исчезает. Тест нужен до того, как выгрузка .gf начнёт считаться эталоном
абсолютного поля.

### 7.2. Как гоняется регрессия

Каждый старый `main` остаётся исполняемым тестом GoogleTest. Внутри он
собирает `Model` и вызывает `PortSolver` или, на шаге миграции
полноволновой части, `FullwaveSolver`. Допуски `EXPECT_*` не ослабляются.

Сходимость описывается парами (h, p), а не одним числом. Для WR-90 на 10 ГГц
PR #2 уже даёт три точки: порядок 1 при h = 4 мм и h = 2 мм, порядок 2 при
h = 4 мм. Ошибка фазы падает при уменьшении h и при росте p. Новые случаи
(коаксиал, измельчённый связанный микрополосок) прикладывают хотя бы две
сетки и проверяют, что ошибка Z и ошибка β не растут.

Ниже отсечки проверяется лист, а не только модуль: γ = +α, |S21| убывает как
e^{−α L}, а не растёт. Это отличает исправление PR #2 от подгонки допуска.

Пассивность линии без потерь: сумма |S|² по строке не выше 1 + окна.
Окно 0.05 у WR-90 остаётся. Для задачи с потерями та же сумма не выше 1.

### 7.3. Что считается поломкой контракта, даже если тест «зелёный»

- Вещественный β принят туда, где нужен γ.
- Два порта одного расчёта нормированы по-разному.
- S11 тождественно нулевой на задаче со скачком сечения в essential-режиме
  и это подано как физический результат.
- Запредельная мода выброшена фильтром «оставить наибольший β» во время
  развёртки, которая эту моду запрашивала.
- Слежение переставило ярлыки при пересечении β, и CSV записал чужой Z.

---

## 8. Расширения

Точки ниже не реализуются сейчас. Они названы, чтобы первая версия не
заварила их в частный случай.

**Потери в диэлектрике.** Уже предусмотрены моделью: εc = εr(1 − j tanδ),
комплексные блоки, γ с ненулевыми α и β одновременно. Фильтр не имеет права
требовать Im(λ) = 0. Импеданс становится комплексным. Пассивность заменяет
унитарность S.

**Потери в проводнике.** Поверхностный импеданс
Zs = (1 + j) sqrt(ω μ / 2σ) для e^{+jωt} и граница `kind: impedance`.
Член зависит от sqrt(ω) и не кэшируется как постоянная матрица. Толстый
металл с объёмным током — другая модель (металл как область с комплексным
ε, сетка скин-слоя). Щель нулевой толщины объёмную модель не выражает.

**Толстые проводники.** Уже входят в первую версию как отверстия PEC, потому
что связанный микрополосок так устроен. Расширение — несколько отверстий и
матрица Z размера N × N, а не новый тип формулировки.

**Анизотропия.** `MaterialLaw` возвращает тензор, сборка ставит
`MatrixCoefficient` в массу и в rot rot. Скалярный интерфейс первой версии
не обрастает параметром «а вдруг тензор». Новая реализация закона материала
подставляет матричный коэффициент. Смешанная блочная структура не меняется.

**PMC.** `kind: pmc` уже есть в модели. В первой версии сборка обязана его
принять как отсутствие главного условия. Отдельной физики нет.

**PML и открытая граница.** `kind: open_boundary` в первой версии
отклоняется с сообщением, что поглотитель не собран. Позже это комплексное
растяжение координат в приграничном слое, частотно-зависимое, без кэша
постоянной жёсткости. Портовый решатель на ограниченном сечении PML не
использует: у порта стенка или проводник.

**Высшие моды.** Запрос `modes` больше единицы, `ModalTerm` в полноволновой
задаче, ортогонализация по мощности. Портовый решатель высшие моды считает
уже в первой версии: фильтр возвращает список, а не одну «фундаментальную».

**Периодические структуры.** Фаза Флоке на паре границ. Это главное условие
связи двух границ, а не новый вид материала. В модель закладывается пара
атрибутов `periodic` с фазой; первая версия такую пару отклоняет.

**Квази-TEM с несколькими диэлектриками и нулевой толщиной** уже покрыт
смешанной задачей и сдвинутым контуром Ампера. Отдельный электростатический
решатель, от которого PR #1 ушёл, не возвращается.

---

## 9. Раскладка, миграция, риски

### 9.1. Каталоги и цели CMake

Корень пространства имён `femem`. Каталог повторяет пространство имён.
Интерфейс лежит в корне модуля, реализация — в `impl/`, как просит стиль
репозитория.

```text
docs/architecture/port_solver.md          этот документ

src/femem/constants/Constants.hpp         c, μ0, ε0, η0, k0(f)

src/femem/model/Model.hpp
src/femem/model/Material.hpp
src/femem/model/Boundary.hpp
src/femem/model/Terminal.hpp
src/femem/model/impl/PiecewiseMaterial.hpp
src/femem/model/impl/AttributeModel.hpp

src/femem/discretization/Discretization.hpp
src/femem/discretization/impl/NedelecH1.hpp

src/femem/formulation/Formulation.hpp
src/femem/formulation/OperatorCache.hpp
src/femem/formulation/impl/PortCutoffFormulation.hpp
src/femem/formulation/impl/PortMixedFormulation.hpp
src/femem/formulation/impl/FullwaveCurlFormulation.hpp
src/femem/formulation/impl/PortBoundaryTerm.hpp

src/femem/solver/Solver.hpp
src/femem/solver/impl/PortSolver.hpp
src/femem/solver/impl/SlepcShiftInvert.hpp
src/femem/solver/impl/MumpsComplex.hpp
src/femem/solver/impl/FullwaveSolver.hpp   заголовок контракта; определение
                                           Solve — вместе с реализацией 3D

src/femem/result/PortMode.hpp
src/femem/result/Gamma.hpp                 OutgoingGamma, OutgoingFromCutoff

src/femem/post/PostProcessor.hpp
src/femem/post/impl/FieldRecovery.hpp
src/femem/post/impl/ModeFilter.hpp
src/femem/post/impl/ModeTracker.hpp
src/femem/post/impl/Normalization.hpp
src/femem/post/impl/Impedance.hpp
src/femem/post/impl/Exporter.hpp

src/femem/transfer/PortTrace.hpp
src/femem/transfer/impl/SubmeshTrace.hpp
src/femem/transfer/impl/ProjectionTrace.hpp
```

Цель CMake `femem` — статическая библиотека. Тестовые исполняемые файлы
линкуются с ней и больше не включают `Auxiliary.hpp` как место, где живёт
физика. Построители сеток (`WaveguideMeshTet`, `PartiallyFilledWaveguideMesh`,
`BuildCrossSection`) остаются в тестах: это фикстуры, не решатель.

Правила SLEPc (инициализация в `main`, nest, `ParallelAssemble` после
`Finalize`, обнуление строк на AIJ) переносятся к библиотеке короткой
заметкой в `src/femem/solver/impl/SlepcShiftInvert.hpp`, чтобы они не
остались только в `.opencode`.

### 9.2. Миграция

Каждый шаг заканчивается зелёными старыми тестами. Допуски не двигаются.

**Шаг 0.** Этот документ.

**Шаг 1.** Библиотека и константы. Перенос без изменения чисел: лист γ,
внутреннее произведение на поверхности, сохранение .gf и ParaView, прямой
решатель MUMPS одним классом вместо `SolveBlockSystem` и копии в
`SolveDriven3D`. `Auxiliary.hpp` становится тонкой обёрткой, тесты ещё
вызывают её. Вещественная перегрузка `Build3DSystem(double)` не
возвращается.

**Шаг 2.** `PortCutoffFormulation` и `PortMixedFormulation` вместо
`PatternAnalysisAll`, `PatternAnalysisBeta` и `PatternAnalysisMixed`.
Сырой λ и γ наружу. Деление Et на γ, если оно ещё нужно для побитового
сравнения .gf, живёт в `LegacyScale` постпроцессора, не в SLEPc.
`PatternAnalysisBeta` удаляется: смешанная задача и задача отсечки
покрывают оба её режима. Тёплый старт, который очищает сам себя, не
переносится.

**Шаг 3.** Одно восстановление H, одна мощность, один ток, одно напряжение.
`PlanarLine.hpp` и `coupled_microstrip_modes.cpp` отдают свои копии
`ReconstructMagneticField`. Zpi микрополоска, КПВ и связанной линии
остаётся в прежнем допуске. Zpv WR-90 остаётся в допуске 5e−2. Появляется
коаксиал, на котором Zpi, Zpv и Zvi совпадают.

**Шаг 4.** `SubmeshTrace` вместо `ModeTo3D` на порядке 1. Интеграл |E|² до
и после переноса совпадает. `FirstOrderTerm` с коэффициентом +γ питает
тесты S. Числа PR #2 воспроизводятся. `TransverseOperatorTerm` проверяется
на той же моде и обязан попасть в то же окно.

**Шаг 5.** Трекер на развёртке WR-90: одна и та же мода TE10 через отсечку,
включая точки с γ = α. Essential-возбуждение всё ещё используется этими
тестами.

**Шаг 6.** Модальный источник и опорная плоскость. Пустой волновод остаётся
в окне PR #2. Отдельный новый тест со скачком сечения проверяет, что S11
ненулевой и что пассивность выполняется. Этот шаг меняет смысл S11
относительно OpenParEM-совместимого essential-режима. Старые сравнения с
OpenParEM3D для однородной по z линии остаются на essential-режиме, пока
числа модального источника не совпадут с ними в уже заданном окне.

Шаг 6 — первая точка, где физика возбуждения намеренно богаче текущих
тестов. Шаги 1–5 чисел не меняют.

### 9.3. Риски

| Риск | Почему вероятен | Как страхуется |
| --- | --- | --- |
| Знак граничной массы снова станет −γ | в учебниках член стоит с другим знаком | регрессия фазы −βL и затухания e^{−α L}; в API нет вещественного β |
| Общий множитель 1/γ разойдётся у Et и Ez | старое деление спрятано в SLEPc | один шаг восстановления; тест TM с аналитическим Ez до того, как .gf станут эталоном абсолютного поля |
| S11 «улучшится» до нуля | essential BC на ведущей грани | модальный источник для любой линии с неоднородностью по z; essential помечен режимом регрессии |
| Подсетка и старый перенос рёбер дадут разный знак ребра | ориентация Неделека | сравнение ∫\|E\|² и проекции моды на саму себя после переноса, допуск уровня машинного шума на порядке 1 |
| Несколько рангов перепутают грани | сегодняшняя сетка порта режется заново, отдельно от объёма | подсетка от параллельного объёма; тест с `mpirun -n 2` на WR-90 хотя бы на шаге 4 |
| Фильтр выкинет TEM как ядро rot | kc = 0 неотличим от градиента без тока | коаксиал и явная ветка «есть проводники и ненулевой ток» |
| Вырождение TE11/TM11 или чёт/нечет перепутается | сортировка по β | ортогонализация по мощности и поворот по знакам токов; связанный микрополосок |
| `GetEigenvector` на два вектора в MFEM 4.9 | уже портит память в комментарии кода | читать один вещественный вектор, пока версия MFEM не обновлена |
| Кэш массы при частотно-зависимом ε | tanδ постоянный кэшируется, Zs(ω) — нет | признак `DependsOnFrequency()` на законе материала, а не глобальный флаг |
| PR #1 и PR #2 не влиты | мастер всё ещё содержит −γ | реализацию не начинать от `master`, пока оба PR не влиты |

---

## 10. Открытые вопросы

1. Формат схемы на диске. В памяти это структуры раздела 3. Для файла
   предлагается YAML без новой обязательной зависимости в первой версии:
   тесты собирают `Model` кодом, как сейчас собирают сетку. Нужен ли разбор
   файла уже на шаге 1, и если да, то YAML, JSON или свой текстовый формат
   в духе `local_materials.txt` OpenParEM?

2. Умолчание нормировки для S. В документе у распространяющейся моды
   умолчание — единичная мощность, а регрессия TE10 до шага 6 остаётся на
   ∫|E|². Подтвердите, что мощность — правильное умолчание библиотеки, а
   не только целевой режим.

3. Когда выключать essential-возбуждение. Шаг 6 предлагает оставить его для
   сравнения с OpenParEM3D, пока модальный источник не попадёт в те же окна
   на однородной по z линии. Можно ли считать essential временным и удалить
   его сразу после этой проверки?

4. Допуск коаксиала. В дереве нет ни сетки, ни теста. Предложение: 1% по Z
   и 1e−3 относительно по β. Если у владельца есть принятая геометрия
   (a, b, εr, частота), её нужно подставить вместо свободно выбранной.

5. Связанный микрополосок на грубой сетке. Воспроизводить ли сегодняшние
   29 Ом и 99 Ом как регрессию «та же сетка», а сходимость к 25.28 Ом и
   85.13 Ом вести отдельным измельчением? PR #1 этот тест удаляет.

6. Задача отсечки. Оставить её отдельной формулировкой ради одной
   факторизации на всю развёртку полого волновода или считать всё
   смешанной задачей и принять повторную комбинацию матриц на каждой
   частоте? Регрессия kc² в обоих случаях выполнима, но проверяемое
   собственное значение разное: kc² против γ².

7. Стандарт языка. CMake стоит на C++20, описание стиля — на C++23.
   Решатель не требует C++23. Поднимать ли стандарт отдельным изменением,
   не смешивая его с переносом физики?

8. Опорная плоскость по умолчанию. В документе это грань сетки, чтобы фаза
   −βL теста TE10 не требовала пояснений. Если в трёхмерных задачах
   владельца опорная плоскость всегда сидит на устройстве, умолчание d = 0
   будет каждый раз переопределяться.

9. PMC, анизотропия, PML. В первой версии PMC принимается как отсутствие
   главного условия, анизотропия и PML отклоняются. Нужно ли включить
   анизотропию в шаг 2, потому что `MatrixCoefficient` меняет сигнатуру
   массы, или оставить её расширением?

10. Версия MFEM. Обход `GetEigenvector` с двумя векторами привязан к 4.9.
    Если сборка уже может перейти на версию, где вызов исправлен, обход не
    стоит закреплять в библиотеке надолго.

---

## 11. Что сделано в первой реализации

Библиотека `femem` собирает портовый спектр: модель разметки, пространства
Неделека и H1, задача отсечки и смешанная задача с кэшем постоянных блоков,
SLEPc shift-invert, цепочка постпроцессоров (поля, фильтр, слежение,
нормировка, импеданс, выгрузка) и `PortSpectrum`. `MumpsComplex` — один
прямой решатель. `FullwaveSolver` считает трёхмерную задачу: на каждой
портной грани граничная масса +γ одной моды (`FirstOrderTerm`), правая
часть ведущего порта 2γ ∫ v·Einc, Einc переносится `ParSubMesh::Transfer`.
На однородном сечении это даёт баланс мощности внутри 0.05. На
микрополоске и КПВ тот же член оставляет около 6% мощности вне одной моды;
|S11|, |S21| и фаза остаются в окне согласованной линии, а допуск столбца
для этих двух проектов — 0.08, как у частично заполненного волновода. Столбцы собираются заново, потому
что `FormLinearSystem` устраняет главные условия на месте. S извлекается
по `field_l2`, Sii = a − 1. Формат разметки — `docs/project_format.md`.
`FullwaveCurlFormulation` и `PortBoundaryTerm` по-прежнему не участвуют:
член +γ записан прямо в `FullwaveSolver`.

Ответы на вопросы раздела 10, принятые как рекомендованные умолчания:

1. Схема разбирается из `projects/<имя>/project.yaml`, сетка лежит рядом.
2. Умолчание нормировки — единичная мощность у распространяющейся моды и
   `field_l2` ниже отсечки. Проекты с S явно просят `field_l2`.
3. Полноволновые проекты идут модальным источником раздела 6.3. Окна S
   прежних тестов TE10 не ослаблены.
4. Коаксиал: воздух, a = 1 мм, b = e·a, 2 ГГц. Допуск 1% по Z и 1e−3
   относительно по β на мелкой сетке.
5. Связанный микрополосок не перенесён: исходника сетки на `master` нет.
6. Задача отсечки остаётся отдельной формулировкой.
7. Стандарт языка не поднимался, CMake остаётся на C++20.
8. Опорная плоскость — грань сетки, d = 0. Сдвиг фазы к другой плоскости
   не применяется.
9. PMC — отсутствие главного условия. Анизотропия, импеданс металла и
   открытая граница в сборке порта отклоняются.
10. Сборка MFEM — 4.9. Мнимая часть вещественного вектора берётся нулём,
    второй `GetEigenvector` не вызывается.

Прочие отличия от текста выше:

- У моды хранится сырое `lambda`, иначе фильтр не отличает TEM задачи
  отсечки (kc² = 0, γ = jk0) от градиентного ядра.
- Формулировка отдаёт собранные матрицы A и B. Стратегия не повторяет
  комбинацию блоков.
- Скалярные Zpi, Zpv и Zvi считаются по первому терминалу и первому пути.
  Матрица линии N×N и поворот по знакам токов не собраны.
- Потери с tanδ ≠ 0 модель принимает и сборка отклоняет: комплексные
  блоки не проверялись тестом.
- Пространство порта строится по `Mesh::Dimension()`. У грани объёма это 2,
  и плоский поворот Фарадея восстанавливает Ht. Если векторная размерность
  не 2, Ht не строится, а мощность однородного TE берётся из ∫|Et|² и γ.
- Hz для классификации не восстанавливается. Класс определяется по доле
  энергии Ez, однородности заполнения и числу проводников.
- Выгрузка CSV в библиотеке — простой журнал. Колонки `plot_propagation.py`
  по-прежнему пишет тест WR-90.
- `Auxiliary.hpp` и `PlanarLine.hpp` остаются генераторами сеток: их вызывает
  `export_projects`. Сами расчёты идут через `run_project` и проекты.
- Задача отсечки собирается как вещественная пара K, M, без эрмитова
  удвоения [K 0; 0 K]. Удвоение повторяло каждую пару и при уничтожении
  nest освобождало одну и ту же матрицу дважды. Фильтр по-прежнему
  снимает дубликаты, если они появятся на смешанной задаче.
