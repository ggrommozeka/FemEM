# 2. Код на сегодняшнем master

Снимок: `711ee8774335c2c9ddcc2145a83ce22754fcaf34`.
PR #6 меняет сборку, CI и один маленький тест `eigen_test`. Физика
солвера совпадает с деревом до этого PR. Строки ниже пересчитаны на
этом снимке.

Устаревшие комментарии, которым верить нельзя:

- `src/femem/solver/Solver.hpp` и поле `DrivenSolution` в
  `src/femem/result/PortMode.hpp` пишут, что `FullwaveSolver` не
  реализован. Класс реализован и вызывается из `run_project`.
- Шапка `FullwaveSolver.hpp` обещает одну факторизацию MUMPS на все
  столбцы. Тело `Solve` собирает `ParSesquilinearForm` заново на каждый
  столбец и каждый раз вызывает `MumpsComplex::SolveBlocked`, который
  создаёт новый `KSP`.
- `docs/architecture/port_solver.md` описывает порт как проект, который
  ещё не начат, и запрещает реализацию `FullwaveSolver`. Документ
  полезен как история контракта γ и порядка постпроцессоров. План работ
  — этот каталог, не раздел 9 того файла.
- `.opencode/instructions/coding-style.md` требует C++23, spdlog и
  запрещает обёртки над типами MFEM. Сборка — C++20
  (`CMakeLists.txt`). Обёртка `fe::Backend` — решение владельца и
  относится только к границе библиотеки. Внутри `MfemBackend` API MFEM
  вызывается как есть.

## 2.1. Как устроен прогон

`src/test/project/run_project.cpp`, 952 строки. Это и оркестратор, и
проверки. Его нужно унести в библиотеку, не меняя чисел.

Порядок в `main`:

1. `MPI_Init`, `mfem::Hypre::Init`, `mfem::MFEMInitializeSlepc`.
2. `project::Project` читает YAML и последовательную сетку.
3. `ParMesh` на `MPI_COMM_WORLD`. Тесты гоняются без `mpirun`, один ранг.
4. На каждый порт — `ParSubMesh::CreateFromBoundary`.
5. Если портов не два, исключение `"a project has two ports"`.
6. Объёмное пространство — только Неделек, `VolumeOrder()` (если
   `volume_order` не задан, берётся `order`).
7. На каждой частоте — `PortSolver::Solve` по каждому порту, выбор моды,
   затем `FullwaveSolver`, если частота входит в верхний ключ
   `fullwave_hz` (пустой или отсутствующий список значит «на каждой
   частоте»).
8. Проверки печатают `PASS` или возвращают 1. Исключение печатается
   как `ERROR …`.

Жёсткая двойка стоит в трёх местах, не в одном:

- `run_project.cpp`: `ports.size() != 2`;
- `FullwaveSolver`: отказ при `couplings.size() < 2`;
- `CheckScattering`: индекс `row * 2 + column`, и в `main` частотные
  окна читают `matrix[0]` (`S11`) и `matrix[2]` (`S21` столбца 0).

Сборка S уже общая: `row * N + column`. Проверки — нет. При снятии
лимита сравнение 2×2 остаётся для старых проектов, а литерал `2` в
индексе нельзя оставлять на пути `N ≠ 2`.

Инициализация MPI / HYPRE / SLEPc остаётся в `main` один раз. Это
правило `.opencode/instructions/eigenvalue-rules.md`. Решатель PETSc
не инициализирует.

## 2.2. Что переиспользовать

| Компонент | Где | Что верно сейчас | Что делать |
| --- | --- | --- | --- |
| Проект | `src/femem/project/Project.hpp`, `Project.cpp` (676 строк) | yaml-cpp 0.8.0. Плоские `SolverOptions`, `ScatteringCheck`, `PortCheck`, `FrequencyCheck`, `Tm11Check` с флагами `*_set`. Незаданное поле не проверяется. Строит `AttributeModel`. | Расширить разбор. Зарезервированные ключи — отказ, см. [04-yaml.md](04-yaml.md). |
| Модель | `model/Model.hpp`, `model/impl/AttributeModel.*` | Таблицы атрибутов. Хранит `map<int, unique_ptr<PiecewiseMaterial>>`, то есть конкретный тип. Наружу отдаёт `const MaterialLaw &`. | Хранить `unique_ptr<MaterialLaw>`. |
| Материал | `model/Material.hpp`, `model/impl/PiecewiseMaterial.hpp` | Изотропные `EpsilonRelative(f)`, `MuRelative(f)`. `epsilon_c = ε0 εr (1 − j tan_delta)`. Нет `sigma`, тензора, `Ms`. | Закон не обрастать ветками. Тензор и феррит — другие классы. Сборку не включать. |
| Границы | `model/Boundary.hpp` | `pec`, `pmc`, `port`, `impedance`, `open_boundary`. В YAML `open` → `open_boundary`. | Оставить enum. |
| Порт, сборка | `formulation/impl/PortForm.hpp` | PEC — essential, PMC — естественное. `open` и `impedance` бросают «not assembled in this version». | Не начинать их сборку в этих PR. |
| Потери | `PortCutoffFormulation.cpp`, `PortMixedFormulation.cpp`, `FullwaveSolver.cpp` | Cutoff требует один однородный без потерь. Mixed и полноволновая задача отклоняют ненулевую мнимую часть. | Сохранить отказ. Комплексные блоки не «догадывать». |
| Пространства | `discretization/Discretization.hpp`, `impl/NedelecH1.cpp` | `ND_FECollection` и `H1_FECollection`. `SpaceKind`: `nedelec`, `h1`, `product_nedelec_h1`. Нет RT, L2, векторного H1. | Закрыть `fe::Backend`. Старый класс не удалять, пока порт на него опирается. |
| Операторы порта | `formulation/Formulation.hpp`, `OperatorCache.hpp` | `MatrixA` / `MatrixB` — `PetscParMatrix`. Кэш из шести `HypreParMatrix`: stiffness, mass epsilon, mass mu, gradient, scalar stiffness, scalar mass. Указатели не владеющие. | Обобщить до `FormSpec` для нового пути. Портовый кэш не ломать в том же PR. |
| Полноволновая задача | `solver/impl/FullwaveSolver.cpp` (369 строк) | Сборка в `Solve`. На каждом порте `VectorFEMassIntegrator` с `+γ`. PEC по `GetEssentialTrueDofs`. Подъём моды — `ParSubMesh::Transfer`. | Перевести на `OperatorLibrary` и `la::`, сохранив коэффициенты. |
| Заглушки 3D-форм | `formulation/impl/FullwaveCurlFormulation.hpp`, `formulation/impl/PortBoundaryTerm.hpp` | `FullwaveCurlFormulation` бросает. `FirstOrderTerm` только хранит `γ`. `TransverseOperatorTerm` и `ModalTerm` не применяются. | Не заполнять их физикой времени. `FirstOrderTerm` может стать данными модального ABC без смены коэффициента. |
| Перенос | `transfer/PortTrace.hpp` | `SubmeshTrace` и `ProjectionTrace` бросают. Рабочий перенос — прямой `ParSubMesh::Transfer` в `FullwaveSolver`. | Не реализовывать `ProjectionTrace`. Подсетка уже есть. |
| Моды | `solver/impl/PortSolver.*`, `result/PortMode.hpp`, `result/Gamma.hpp` | SLEPc shift-invert. Постпроцессоры по порядку: поле, фильтр, трекер, нормировка, импеданс, экспорт. `PortMode` хранит `ParGridFunction` на подсетке грани. | Взять конвейер. Снимать `ParGridFunction` с `PortMode` отдельным PR, не первым. |
| SLEPc | `solver/impl/SlepcShiftInvert.hpp` | Nest через `MatCreateNest`. `MatConvert(MATSAME)` из nest в nest не используется. Mixed переводит nest в AIJ, чтобы `MatZeroRowsColumns` видел `G`. `GetEigenvector` на два вектора в MFEM 4.9 портит память; читается один вещественный вектор. | Правила не отменять. Они продублированы в заголовке, источник — `eigenvalue-rules.md`. |
| MUMPS | `solver/impl/MumpsComplex.cpp` | `KSPPREONLY`, `PCLU`, `MATSOLVERMUMPS`. Два входа: блоки `Ar`,`Ai` и уже собранный эрмитов блок. | Это основа `la::LinearSolver` для прямого решателя. Настройки KSP не менять. |
| Постпроцессоры | `post/PostProcessor.hpp`, `post/impl/*` | Меняют `PortSpectrum` на месте. `Exporter` дописывает CSV. | Оставить для порта. Наблюдатели времени — другие типы, объявления. |
| ParaView | `src/test/RectangularWaveguide/Auxiliary.hpp` | `ParaViewDataCollection` в тестовых помощниках. Эти `.cpp` в `CMakeLists.txt` не входят. | В библиотеку не переносить, пока нет задачи записи полей. |
| Константы | `constants/Constants.hpp` | `c`, `μ0`, `ε0`, `η0`, `Wavenumber`, `AngularFrequency`. `std::numbers::pi`. | Единственный источник. Не заводить второй `pi`. |
| Стиль библиотеки | каталог `src/femem` | Интерфейс в корне модуля, `final` в `impl/`, `using Parent`, Doxygen, табы, `#pragma once`. | Новые файлы так же. |

В `src/femem` нет интегрирования по времени, нет `HypreAMS`, нет `HyprePCG`,
нет RT и L2. `src/test/slau/hypre_test/hypre_test.cpp` умножает
трёхдиагональную `HypreParMatrix` на вектор. `eigen_test` использует
`L2_FECollection` как маленькую фикстуру, не как пространство Максвелла.

## 2.3. Сетки проектов

Тип элемента проверен по первым элементам файлов (MFEM: 4 — тетраэдр,
5 — гексаэдр).

| Проект | Элементы | Тип |
| --- | --- | --- |
| `wr90_te10`, `wr90_sweep` | 6600 | тетраэдры |
| `wr90_modes` | 10800 | тетраэдры |
| `part_filled_extract` | 5400 | тетраэдры |
| `part_filled_clone` | 8640 | тетраэдры |
| `part_filled_slab` | 108000 | тетраэдры |
| `coax_tem` | 1536 | гексаэдры |
| `tm11` | 1152 | гексаэдры |
| `microstrip` | 4224 | гексаэдры |
| `cpw` | 4256 | гексаэдры |

Старые сетки не перестраивать. Новые задачи и тест `fe_boundary` —
тетраэдры. КПВ считается порядком 2: порядок 3 на этой сетке в
`docs/project_format.md` оценён примерно в 15 ГБ на один процесс.

## 2.4. Что собирает CTest

Десять проектов и четыре маленьких теста. Имена из `CMakeLists.txt`:

- `project_wr90_te10`, `project_wr90_sweep`, `project_wr90_modes`
- `project_part_filled_slab`, `project_part_filled_clone`,
  `project_part_filled_extract`
- `project_microstrip`, `project_cpw`, `project_coax_tem`, `project_tm11`
- `gamma_sheet`, `solve_3x3_system`, `eigen_test`, `hypre_test`

Таймаут проекта — 1800 с, маленького теста — 600 с. Джоба CI — 360 мин
(`.github/workflows/ci.yml`).

Файлы `src/test/RectangularWaveguide/*.cpp`, `CoaxialWaveguide`,
`Coplanar`, `Microstrip` в текущий CMake не входят. Это не регрессия.
Не удалять их в первых PR и не возвращать в CTest.

Окна S и портов лежат в `projects/*/project.yaml` и описаны в
`docs/project_format.md`. Генератор сеток — `src/tools/export_projects.cpp`;
в репозиторий коммитятся сами `.mesh`.

## 2.5. Сборка, которую нельзя сломать

| | |
| --- | --- |
| Версии | `extern/manifest.py`, таблица в `INSTALL.md` |
| MFEM | 4.9, MPI, METIS, HYPRE, MUMPS, PETSc, SLEPc, `MFEM_USE_EXCEPTIONS=YES` |
| PETSc | 3.24.5, вещественный double, HYPRE, MUMPS |
| SLEPc | 3.24.3, тот же скаляр, что PETSc |
| HYPRE | 3.1.0, вещественный |
| MUMPS | 5.7.3 (superbuild 5.7.3.1), s/d/c/z |
| yaml-cpp | 0.8.0 |
| Язык | C++20, `<format>` не использовать (`INSTALL.md`: g++ 12 в Debian 12) |
| Linux | `scripts/build-linux.sh`, пресет `linux` |
| MSYS2 | `scripts/build-msys2.sh`, пресет `msys2`, оболочка UCRT64 или MINGW64 |

Префикс зависимостей — `extern/prefix`. Каталоги `build/`, `install/`,
`extern/prefix/`, `extern/sources/` в git не входят. Секретов и токенов
в дереве нет; `install.py` их не читает.

## 2.6. API, сверенный с закреплёнными архивами

Не прогонялось. Читались заголовки распакованного тега, который
указывает манифест.

| Факт | Где смотрели | Статус |
| --- | --- | --- |
| `SecondOrderTimeDependentOperator::ImplicitSolve(fac0, fac1, x, dxdt, k)` | `mfem-4.9/linalg/operator.hpp` | сигнатура совпала |
| `NewmarkSolver(beta=0.25, gamma=0.5)`, `GeneralizedAlpha2Solver` | `mfem-4.9/linalg/ode.hpp` | классы есть; в слой времени их не ставить |
| `SIAVSolver` | тот же файл | это симплектический интегратор `(q, p)`, не чехарда Максвелла |
| `ParSubMesh::CreateFromDomain`, `CreateFromBoundary`, `Transfer`, `GetParentElementIDMap` | `mfem-4.9/mesh/submesh/psubmesh.hpp` | есть. Атрибуты подобласти должны задавать одно связное подмножество. Родитель живёт дольше подсетки |
| `HyprePCG`, `HypreGMRES`, `HypreBoomerAMG`, `HypreAMS` | `mfem-4.9/linalg/hypre.hpp` | классы есть |
| `DiscreteGrad`, `DiscreteCurl` | тот же заголовок | в комментарии — ND1 и RT0, не произвольный порядок |
| Старшие ND/RT/L2/H1 | `mfem-4.9/fem/fe_coll.hpp` | коллекции есть |
| `DiscreteLinearOperator` | `mfem-4.9/fem/bilinearform.hpp` | общий путь для `G` и `C` порядка выше 1 |
| `PetscParMatrix` из `HypreParMatrix` | `mfem-4.9/linalg/petsc.hpp` | по умолчанию `PETSC_MATAIJ` (копия). `PETSC_MATHYPRE` — обёртка без копии: исходную HYPRE-матрицу нельзя уничтожать. Действующий код использует умолчание AIJ |
| `PCHYPRESetDiscreteGradient`, `PCHYPRESetDiscreteCurl`, `PCSetCoordinates` | `petsc-3.24.5/include/petscpc.h` и `src/ksp/pc/impls/hypre/hypre.c` | есть. AMS через PETSc требует градиент и координаты либо интерполянты. Это не путь по умолчанию |
| `TSALPHA`, `TSALPHA2` | `petsc-3.24.5/include/petscts.h` | строки типов есть. Адаптер не писать |
| MUMPS BLR | `petsc-3.24.5/.../mumps.c`, опция `-mat_mumps_icntl_35` | ключ есть. В сборке FemEM не включён и не включается |
| AMS на старшем порядке Неделека | `hypre-3.1.0/src/docs/usr-manual/solvers-ams.rst`, раздел High-order | руководство HYPRE описывает интерфейс через матрицу интерполяции `Π`. Численно в этом репозитории не проверялось. `HypreAMS` в MFEM хранит `Pi`, `Pix`, `Piy`, `Piz` |

Не проверено и не блокирует работу:

- есть ли в текущем deal.II симплексный Неделек;
- скорость и память `MATHYPRE` против AIJ на задачах репозитория;
- устойчивость `HypreAMS` на кривых тетраэдрах и на порядке 2 (КПВ).
  Перед первым боевым включением AMS нужен тест `fe_boundary` на
  порядках 1 и 2, см. [06-verification.md](06-verification.md).
