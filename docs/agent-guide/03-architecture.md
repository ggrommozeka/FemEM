# 3. Целевая архитектура

Эскизы, не код для слепого копирования. Стиль репозитория: интерфейс
в корне модуля, `final` в `impl/`, Doxygen, табы, `using Parent`.
Поля — данные. Функторы MFEM наружу не выходят.

Общая основа вводится в фазе 1 и после этого не перестраивается.
`PortSolver` и `FullwaveSolver` — тонкие классы фазы 1. `Newmark` и
`LeapfrogMaxwell` — тонкие классы фазы 2. `LlgLocalMidpoint` и
`CouplingScheduler` — тонкие классы фазы 3. Они составляют формы,
матрицы и `la::LinearSolver`. Сетку, пространства, виды форм, материалы
и бэкенд они не подменяют своими. Матрица использования — раздел 3.8,
эскизы состава — раздел 3.9. Фазы 2 и 3 сейчас не реализуются.

Граница проходит по форме, не по точке квадратуры. Виртуальный вызов —
«собери `(ε E, v)` по атрибутам». Цикл по элементам остаётся внутри
`MfemBackend`.

Во временном цикле, когда он появится, бэкенд на каждом шаге не
вызывается. Шаг — это `MatMult` и `KSPSolve`. Исключения — зонд и запись
поля раз в N шагов. Сейчас временного цикла нет; правило нужно, чтобы
интерфейс его не запретил.

## 3.1. Слои

```mermaid
flowchart TD
  Y[project.yaml] --> P[ProblemSpec]
  P --> A[Analysis: port или frequency сейчас]
  subgraph neutral[Без типов MFEM]
    A
    OL[OperatorLibrary]
    LA[la: Mat Vec KSP]
    PS[PortSolver]
    FW[FullwaveSolver]
    T[TimeIntegrator объявление]
    C[CouplingScheduler объявление]
    O[Observers объявление]
  end
  MB[MfemBackend]
  A --> OL
  OL --> MB
  MB -->|Mat Vec G C Div Transfer| LA
  MB -->|HypreAMS как LinearSolver| LA
  OL --> LA
  LA --> PS
  LA --> FW
  PS --> FW
  LA --> T
  C --> T
  T --> O
```

`TimeIntegrator`, `CouplingScheduler` и наблюдатели на диаграмме — чтобы
было видно, куда они сядут. Файлы этих типов содержат объявления.
Определений шага нет.

| Слой | Что может включать | Чего включать не может |
| --- | --- | --- |
| `femem::project`, будущий `ProblemSpec` | YAML, структуры данных, `std` | `mfem.hpp`, PETSc |
| `femem::la` | PETSc `Vec` / `Mat` / `KSP` / `PC`, MPI | `mfem.hpp`, формы, физику |
| `femem::fe` | интерфейс без MFEM | в заголовке `Backend.hpp` нет `mfem.hpp` |
| `femem::fe::impl` | MFEM, HYPRE, сборка, `HypreAMS` | знания о γ, S, LLG |
| `femem::formulation` | `FormSpec`, `OperatorLibrary`, вызовы `Backend` и `la` | `mfem.hpp` после перевода. Старые `Port*Formulation` снимаются отдельным PR |
| `femem::solver` | порт, полноволновая задача, SLEPc, MUMPS через `la` | новые `#include "mfem.hpp"`. Старые включения уходят в PR переноса |
| `femem::time`, `femem::coupling` | объявления на `la::Vector` | `.cpp` с шагом, MFEM, PETSc TS |
| `femem::post` | действующие постпроцессоры порта | запись ParaView, пока её нет в контракте вывода |
| `src/test` | MFEM в фикстурах, GTest | физику, которой нет в библиотеке |

Общих фабрик бэкенда нет. `main` или оркестратор делает
`fe::MfemBackend backend(comm)` напрямую.

## 3.2. Линейная алгебра

Тонкие RAII-обёртки. Настройки действующего MUMPS сохраняются.

```cpp
namespace femem::la
{

class Vector { /* Vec, размер true dof */ };
class Matrix { /* Mat, MATAIJ, как PetscParMatrix по умолчанию */ };

class LinearSolver
{
	public:
	virtual ~LinearSolver() = default;
	virtual void SetOperator(const Matrix &matrix) = 0;
	virtual void Solve(const Vector &rhs, Vector &x) = 0;
	virtual int Iterations() const = 0;
};

struct LinearSpec
{
	enum class Kind { mumps, pcg_jacobi, pcg_ams };
	Kind kind = Kind::mumps;
	double rel_tol = 1.0e-10;
	int max_iter = 500;
};

// mumps и pcg_jacobi. pcg_ams здесь не создаётся: ему нужен FE-space.
std::unique_ptr<LinearSolver> MakeLinearSolver(const LinearSpec &spec);

}
```

`mumps`: `KSPPREONLY`, `PCLU`, `MATSOLVERMUMPS`. Комплекс по-прежнему
вещественный блок 2N. `SetOperator` факторизует один раз, `Solve` можно
звать повторно. Пока полноволновая задача собирает матрицу на каждый
столбец, оркестратор вызывает `SetOperator` на каждый столбец. Один
вызов на все столбцы допустим только в PR, где все старые окна S
проходят без правки допусков.

`pcg_jacobi` — будущая масса Неделека в чехарде. В частотных PR не
подключается к S-параметрам.

`pcg_ams` создаёт только `MfemBackend`, потому что `HypreAMS` в MFEM 4.9
строится из `ParFiniteElementSpace` (и сам собирает `G` и `Π`).
Наружу выходит тот же `la::LinearSolver`. Координаты и `G` в слой
`la` для AMS не тащить. `PCHYPRE` в PETSc 3.24.5 умеет AMS, это запасной
путь, не умолчание.

Дискретные `G`, `C`, `Div` и переносы родитель–область и объём–грань
бэкенд отдаёт уже как `la::Matrix`. Их потребители — чехарда, закон
Гаусса, LLG. Собрать матрицы в частотном этапе нужно, шагать по ним — нет.

## 3.3. Бэкенд

Один интерфейс. Реализация `MfemBackend final` в `fe/impl/`.

```cpp
namespace femem::fe
{

enum class SpaceKind { h1, h1_vector, nedelec, raviart_thomas, l2 };
enum class DeRhamMap { gradient, curl, divergence };

enum class FormKind
{
	mass,
	curl_curl,
	diffusion,
	mixed_weak_curl,
	mixed_mass,
	boundary_tangential_mass
};

struct SpaceHandle { int id = -1; };
struct RegionHandle { int id = 0; }; // 0 = вся сетка

struct Coefficient
{
	std::map<int, double> scalar;
	std::map<int, std::array<double, 9>> tensor; // строчная укладка 3x3
	const la::Vector *field = nullptr;           // заготовка под Ms m
	SpaceHandle field_space;
};

struct FormSpec
{
	FormKind kind;
	SpaceHandle trial;
	SpaceHandle test;
	Coefficient coefficient;
	std::vector<int> domain;
	std::vector<int> boundary;
};

class Backend
{
	public:
	virtual ~Backend() = default;
	virtual void LoadMesh(const std::string &path, MPI_Comm comm) = 0;
	virtual RegionHandle CreateRegion(const std::vector<int> &volume_attributes) = 0;
	virtual RegionHandle CreateFaceRegion(const std::vector<int> &boundary_attributes) = 0;
	virtual SpaceHandle CreateSpace(RegionHandle region, SpaceKind kind, int order) = 0;
	virtual std::vector<PetscInt> EssentialDofs(
		SpaceHandle space, const std::vector<int> &boundary) const = 0;
	virtual la::Matrix Assemble(const FormSpec &form) = 0;
	virtual la::Matrix Discrete(DeRhamMap map, RegionHandle region) = 0;
	virtual la::Matrix Transfer(SpaceHandle from, SpaceHandle to) = 0;
	virtual std::unique_ptr<la::LinearSolver> MakeFieldSolver(
		SpaceHandle nedelec, const la::LinearSpec &spec) = 0;
	virtual void Evaluate(
		SpaceHandle space, const la::Vector &field,
		const std::vector<std::array<double, 3>> &points,
		std::vector<double> &values) = 0;
	virtual void WriteFields(const OutputSpec &spec, double time, const StateView &state) = 0;
};

}
```

`MakeFieldSolver` для `pcg_ams` строит `HypreAMS` на пространстве
Неделека и прячет его в `KSP`. Для `mumps` и `pcg_jacobi` можно
делегировать в `la::MakeLinearSolver`, матрица уже PETSc. Трёх веток
достаточно: MUMPS считает частотную систему и может считать `K_eff`,
`pcg_ams` считает `K_eff` во времени, `pcg_jacobi` считает массу
Неделека в чехарде. Четвёртый вид решателя — повод спросить владельца,
а не новый интерфейс.

`Discrete(gradient)` — отображение `H1(p) → ND(p)`, не свободная функция
`DiscreteGrad`, у которой в заголовке MFEM 4.9 написано ND1.
`Discrete(curl)` — `ND(p) → RT(p-1)`. `Discrete(divergence)` — `RT → L2`.
Порядок 1 обязателен в тесте. Порядок 2 — тоже, потому что КПВ считается
порядком 2; AMS на этом порядке численно ещё не измерен.

`CreateRegion` опирается на `ParSubMesh::CreateFromDomain`. В MFEM 4.9
атрибуты должны отмечать одно связное подмножество, родитель живёт
дольше подсетки. Несвязный феррит двумя компонентами одним регионом
не собирать: это ограничение библиотеки, его надо вернуть ошибкой
разбора, когда появится `magnetic`, а не молчаливым `ParSubMesh`.

`Evaluate` и `WriteFields` в частотных PR можно оставить с
`throw std::logic_error`, если сигнатуры уже в заголовке. Вызывать их
некому.

Коэффициент-тензор и `field` в `Assemble` для частотных форм не
используются. Если `FormSpec` их принёс, бэкенд бросает
`"tensor coefficients are not implemented yet"`, а не подставляет след.

## 3.4. Частотный путь

`OperatorLibrary` по `ProblemSpec` просит бэкенд собрать формы. Она не
собирает «частотную систему» и не знает про `k0` и `γ`: коэффициенты
подставляет тонкий решатель. Проводимость времени — `FormKind::mass`
с картой `sigma`, не отдельный `FormKind`. Граничная масса `+γ` и
будущая `M_Y` — один `boundary_tangential_mass`. Член `(Ms m, curl v)`
фазы 3 — уже объявленный `mixed_weak_curl` с `Coefficient::field`.
Пока тензор или `field` заданы, `Assemble` бросает
`not implemented yet`.

Частотный путь просит те формы, которые уже собирают
`PortCutoffFormulation`, `PortMixedFormulation` и `FullwaveSolver`.

Полноволновая задача на частоте `f`, `k0 = constants::Wavenumber(f)`:

- объём: `(μr^{-1} curl u, curl v) − k0² (εr u, v)`;
- каждая портная грань: граничная масса с коэффициентом `+γ` моды
  этого порта;
- PEC: `EssentialDofs`, нули в решении, без вклада в матрицу от стенок;
- правая часть только у ведущего порта: `2γ` от граничной массы
  единичного коэффициента, применённой к поднятому `Einc`;
- вычет падающей волны при извлечении `Sii`.

`PortSolver` по-прежнему SLEPc на паре `A`, `B`. Для cutoff пара
вещественная, `γ(f)` считается в `OutgoingFromCutoff`. Для mixed блоки
остаются теми, что записаны в шапке `PortMixedFormulation.hpp`, включая
обнуление строк `G` и `Gᵀ` на уже собранном AIJ.

Профиль моды для нового пути — `la::Vector` на грани. Подъём в объём —
`Backend::Transfer`. Пока `PortMode` хранит `ParGridFunction`, перевод
делается на границе `MfemBackend` в том PR, который переключает
полноволновую задачу, и не протекает обратно в постпроцессоры.

Выбор решателя частотной задачи остаётся MUMPS. AMS в этот решатель не
включать: окна S сняты на MUMPS. `MakeFieldSolver(..., pcg_ams)` живёт
для будущего `K_eff` и для теста, что объект создаётся.

## 3.5. Материалы

```cpp
namespace femem::model
{

class MaterialLaw { /* как сейчас: Attribute, Name, EpsilonRelative, MuRelative */ };

class IsotropicLaw final : public MaterialLaw
{
	// бывший PiecewiseMaterial, плюс sigma = 0.
	// Частотная сборка sigma не применяет. YAML-ключ sigma фаза 1 отклоняет.
	// Фаза 2 читает тот же слот в M_sigma.
};

// Не участвует в сборке. YAML этот объект не создаёт, пока ключ запрещён.
struct TensorLaw final : public MaterialLaw
{
	std::array<std::complex<double>, 9> epsilon{};
	std::array<std::complex<double>, 9> mu{};
};

struct FerriteLaw
{
	double ms_a_m = 0.0;
	double alpha = 0.0;
	double gamma_rad_s_t = 1.760859e11;
	std::array<double, 3> axis{0.0, 0.0, 1.0};
	double ku_j_m3 = 0.0;
	std::array<double, 3> m0{0.0, 0.0, 1.0};
};

}
```

`AttributeModel` хранит `unique_ptr<MaterialLaw>`. Частотный код
по-прежнему динамически приводит к изотропному закону и отклоняет
потери `tan_delta`. Ветки `if (ferrite)` в сборке curl-curl нет. Если
материал станет ферритом, `μr` в Максвелле не используется: отклик даёт
`m`, а зависимость формы от поля — указатель `Coefficient::field`, не
новый виртуальный метод закона и не тип MFEM. Фаза 3 заполняет этот
указатель. Иерархию `MaterialLaw` она не меняет.

## 3.6. Зарезервированные объявления

Заголовки компилируются. Методов с телом шага нет: либо чистые
виртуальные в базовом классе, либо класс без `Step`, с комментарием
`not implemented`. Не наследовать реальный Ньюмарк «впустую».

```cpp
namespace femem::time
{

struct StepInfo { double t = 0.0; double dt = 0.0; long index = 0; };

// Слоты объявляются сразу. Пустой optional фаза 1 не заполняет.
// Фаза 2 пишет e, de, dde и для чехарды b. Фаза 3 пишет m.
// Добавить слот позже — смена общего интерфейса, её надо спросить.
struct State
{
	std::optional<la::Vector> e;
	std::optional<la::Vector> de;
	std::optional<la::Vector> dde;
	std::optional<la::Vector> b;
	std::optional<la::Vector> m;
};

class TimeIntegrator
{
	public:
	virtual ~TimeIntegrator() = default;
	virtual void Init(State &state, double t0) = 0;
	virtual void Step(State &state, StepInfo &step) = 0;
	virtual double MaxStableStep() const = 0;
};

class Observer
{
	public:
	virtual ~Observer() = default;
	virtual void OnStep(const StepInfo &step, const State &state) = 0;
	virtual void Finish() = 0;
};

// Имена будущих классов, без определений Step:
// Newmark, GeneralizedAlpha, LeapfrogMaxwell, LlgLocalMidpoint, LlgExplicitRk

struct NewmarkParams { double beta = 0.25; double gamma = 0.5; };

}
```

```cpp
namespace femem::coupling
{

class FieldTransfer
{
	public:
	// P_rt: RT родителя -> RT региона, P_h: L2-проекция RT -> H1^3
	// собираются бэкендом один раз.
	// Сигнатуры только в комментарии либо с = delete.
	// Неопределённый символ без тела не оставлять: библиотека должна линковаться.
	void FluxToField(const la::Vector &b_parent, la::Vector &h_region) = delete;
	const la::Matrix &MagnetizationCurl() const = delete;
};

class CouplingScheduler; // lie | strang | strang_iterated, подшаги LLG

}
```

Смысл `FluxToField`, когда его разрешат писать: `h = μ0^{-1} B − Ms m`.
Тело не писать: оно позовёт несуществующий шаг.

Сигналы (`gaussian`, `modulated_gaussian`, `ricker`, `ramped_sine`) —
имена в зарезервированном YAML, не классы с аналитической производной,
пока нет временного источника.

Модальный ABC во времени — тот же `+γ`, что уже стоит в частотной
задаче, с `Y(ω)`, взятым на `mode_hz`. Для TEM он широкополосный сам
по себе. Для TE10 `Y(ω) = β/(ωμ)` точен около `mode_hz`. Широкополосное
обобщение не проектировать кодом.

## 3.7. Чего в интерфейсе быть не должно

- Ключ выбора библиотеки, реестр, плагин, `if (dealii)`.
- Обёртка каждого класса MFEM (`Mesh`, `GridFunction`, `Coefficient`).
- Вызов бэкенда из внутреннего шага интегратора.
- `mfem::NewmarkSolver`, `mfem::SIAVSolver`, `TSALPHA2` как реализация.
- Сосредоточение массы на тетраэдрах.
- Вторая копия констант или вторая формула γ.
- Второй `OperatorLibrary`, второй `LinearSolver` или вторая модель
  материала для времени и для LLG.

## 3.8. Матрица повторного использования

Строка — общий интерфейс. Столбец — решатель. Клетка говорит, как
фаза обращается с уже введённым интерфейсом.

«Как есть» значит: те же типы и сигнатуры, без нового метода.
«Расширяется» значит: тот же тип, фаза начинает заполнять слот,
который фаза 1 уже объявила и не использовала в расчёте, либо снимает
отказ YAML с уже зарезервированного ключа.
«Новое» значит: тонкий класс сверху. Новое в общем слое в этой таблице
не предусмотрено. Если реализация фазы 2 или 3 не укладывается в клетку,
это смена интерфейса: остановиться и спросить владельца.

| Интерфейс | Фаза 1. Частотное волновое | Фаза 2. Время: Ньюмарк и чехарда | Фаза 3. Максвелл + LLG |
| --- | --- | --- | --- |
| Пространства и `G`, `C`, `Div` | Как есть: `ND`, `H1` смешанного порта, `G`. `RT`, `L2`, `C`, `Div` собираются и проверяются, в S не входят | Как есть: `ND` для E, `RT` для B, `C` в Фарадее, `G` в законе Гаусса, `Div·C = 0` | Как есть, плюс уже объявленное векторное `H1` на регионе для `m` и `Transfer` родитель↔регион |
| `OperatorLibrary` | Как есть: `curl_curl`, `mass` для `ε` и `1/μ`, `boundary_tangential_mass` для `+γ`. `mixed_weak_curl`, тензор и `field` объявлены и бросают, если заданы | Как есть. Проводимость — та же `mass` с `sigma`. `M_Y` — та же граничная масса. `k0` и `γ` в вид формы не добавляются | Как есть. `(Ms m, curl v)` — тот же `mixed_weak_curl` и `Coefficient::field`. Новый вид формы не заводится |
| Материалы | Как есть: `IsotropicLaw`. Слот `sigma = 0` не применяется. `TensorLaw` и `FerriteLaw` без сборки. Ключи YAML отклоняются | Расширяется: читается тот же слот `sigma` в `M_sigma`. Иерархия законов не меняется | Расширяется: заполняется `FerriteLaw` и указатель поля. `μr` рядом с `magnetic` по-прежнему запрещён тем же разбором |
| Границы и порты | Как есть: PEC, порт, `+γ`, профиль `la::Vector`, ведущий порт — аргумент, не зашитый столбец | Как есть для PEC и массы порта. Новое — тонкие `TimeSignal` и `ModalPortExcitation`, они умножают уже существующую правую часть, не новый `BoundaryKind` | Как есть. Магнитная область — `Region`, не новая граница |
| `la::LinearSolver` | Как есть: MUMPS, эрмитов блок 2N как укладка данных, не как тип матрицы. `SetOperator` / `Solve` | Как есть: один `SetOperator` на `K_eff` (`pcg_ams` или MUMPS) и на массу чехарды (`pcg_jacobi`) | Как есть для шага Максвелла. Новое — узловой 3×3 внутри `LlgLocalMidpoint`, не новый глобальный KSP |
| Вывод | Как есть: постпроцессоры порта и S. `Evaluate` / `WriteFields` объявлены и могут бросать | Расширяется: те же `Observer` и `Evaluate`. Новые подклассы — энергия, Гаусс, зонд, FFT в S той же раскладки `row * N + column` | Как есть плюс новые `Observer` для `\|m\|` и магнитной энергии |
| Проект и YAML | Как есть: сегодняшние ключи. Резерв отклоняется по именам из [04-yaml.md](04-yaml.md) | Расширяется: снимается отказ с `analysis` времени, `sources`, `output`, `sigma`. Имена не переименовываются | Расширяется: снимается отказ с `magnetic` и `materials[].magnetic`. Второй схемы нет |
| MPI и сетка | Как есть: `main` инициализирует MPI, HYPRE, SLEPc; `ParMesh` | Как есть | Как есть. `CreateRegion` с тем же ограничением MFEM: одно связное подмножество |
| `fe::Backend` | Как есть: одна реализация `MfemBackend`, AMS внутри | Как есть. Шаг бэкенд не вызывает, кроме зонда и записи раз в N шагов | Как есть. Переносы LLG — уже собранные `la::Matrix` |
| Тонкие решатели | Новое и реализуется: `PortSolver`, `FullwaveSolver` | Новое, не сейчас: `Newmark`, `LeapfrogMaxwell`, источники, наблюдатели | Новое, не сейчас: `LlgLocalMidpoint`, тела `FieldTransfer`, `CouplingScheduler` |

## 3.9. Как решатель собирается из тех же интерфейсов

Эскизы показывают состав. Тел `Step` в репозитории нет, и фаза 1 их
не добавляет.

Частотный волновой решатель, фаза 1, это рабочий класс:

```cpp
class FullwaveSolver final : public Solver
{
	// Составляет, не собирает формы сам:
	//   Assemble(curl_curl), Assemble(mass), Assemble(boundary_tangential_mass)
	//   PortSolver отдаёт la::Vector грани и gamma
	//   Backend::Transfer поднимает моду в объём
	//   la::LinearSolver kind = mumps, SetOperator + Solve
	// Коэффициенты k0^2 и +gamma подставляет этот класс.
};
```

Временной Ньюмарк, фаза 2, не реализуется сейчас:

```cpp
class Newmark final : public time::TimeIntegrator
{
	// Те же FormKind::mass, curl_curl, boundary_tangential_mass.
	// M_eps, M_sigma, M_Y, K_curl постоянны при фиксированном dt.
	// K_eff собирается один раз и отдаётся la::LinearSolver
	//   (pcg_ams через MfemBackend::MakeFieldSolver или mumps).
	// Step — новая правая часть и один Solve. Backend внутри Step нет.
	// NewmarkParams: beta = 0.25, gamma = 0.5.
};
```

Чехарда, фаза 2, не реализуется сейчас:

```cpp
class LeapfrogMaxwell final : public time::TimeIntegrator
{
	// b обновляется умножением на la::Matrix, которую Backend::Discrete(curl)
	// уже отдал в фазе 1.
	// Шаг E — la::LinearSolver kind = pcg_jacobi на FormKind::mass.
	// Div·C = 0 проверяется тем же fe_boundary, новым оператором не становится.
};
```

Связка Максвелл + LLG, фаза 3, не реализуется сейчас:

```cpp
class LlgLocalMidpoint
{
	// FerriteLaw и la::Vector m, h на регионе.
	// Узлы независимы. Глобального Backend и KSP в шаге нет.
};

class CouplingScheduler final : public time::TimeIntegrator
{
	// Составляет уже существующее:
	//   time::TimeIntegrator &maxwell   — Newmark или LeapfrogMaxwell
	//   LlgLocalMidpoint
	//   FieldTransfer
	//     Backend::Transfer родитель↔регион, собран один раз
	//     FormKind::mixed_weak_curl с Coefficient::field = Ms m
	// Схема подшагов strang | strang_iterated — поле этого класса,
	// не новый планировщик в app/.
};
```

`FieldTransfer::FluxToField`, когда его разрешат, делает
`h = μ0^{-1} B − Ms m`. В фазе 1 метод `= delete`. Фаза 3 пишет тело,
сигнатуру не меняет.
