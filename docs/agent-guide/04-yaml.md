# 4. YAML

Действующий контракт — [`docs/project_format.md`](../project_format.md).
Этот файл добавляет только то, что нужно агенту: что уже читается, что
зарезервировано, как отказывать.

Стиль ключей сохраняется: списки по атрибутам, единицы СИ в имени ключа
(`hz`, `m`, `a_m`). Разбор бросает `std::runtime_error`, `run_project`
печатает `ERROR …` и возвращает 1.

## 4.1. Ключи, которые разбор уже принимает

Обязательные: `name`, `order` (≥ 1), `mesh`, `materials`, `boundaries`,
`ports`, `frequency`.

`materials[]`: `attribute`, `name`, `epsilon_r`, необязательные `mu_r`
(по умолчанию 1), `tan_delta` (по умолчанию 0).

`boundaries[]`: `attribute`, `name`, `kind` = `pec` | `pmc` | `port` |
`impedance` | `open`. Неизвестное имя — ошибка с именем поля.

`ports[]`: `name`, `boundary_attribute`, необязательные
`length_to_reference_m` и `frame` (`origin`, `u`, `v`).

`frequency`: ровно один из `hz`, `list_hz`, `start_hz`+`stop_hz`+`step_hz`.
Шаг строго положительный.

Необязательные верхнего уровня: `units` (`m` | `mm` | `um`),
`mesh_scale`, `volume_order`, `conductors`, `terminals`, `paths`,
`solver`, `checks`, `fullwave_hz`. Последний читается из корня файла,
не из блока `frequency` (`Project.cpp`, ключ `wr90_modes`). Пустой или
отсутствующий список означает полноволновой расчёт на каждой частоте.
`volume_order`, если не задан, совпадает с `order`
(`Project::VolumeOrder`).

`solver`: `formulation` (`cutoff` | `mixed`), `modes`, `buffer`, `target`,
`beta_guess`, `normalization` (`field_l2` | `power`), `legacy_scale`.
Это настройка задачи порта. Имя `solver` не переиспользовать под
линейный решатель.

`checks`: `ports`, `scattering`, `frequencies`, `tm11`. Незаданные поля
не проверяются. Смысл окон — в `project_format.md`. Менять числа в
существующих файлах нельзя.

Чего разбор сегодня не делает: неизвестный верхний ключ молча
игнорируется. Это и есть дыра, которую закрывает первый PR для
зарезервированных имён.

## 4.2. Поведение без новых ключей

Десять проектов в `projects/` новых ключей не содержат. Они должны
считаться как сейчас: порт на всей сетке частот, полноволновая задача
на `fullwave_hz` или на всех частотах, если список пуст.

Отдельный ключ `analysis` для этого не требуется. Когда он появится,
отсутствие ключа остаётся сегодняшним поведением. Не заставлять старые
файлы получать `analysis:`.

## 4.3. Зарезервированные ключи

Пока временная область и LLG не открыты владельцем, разбор отклоняет
перечисленные ключи. Текст исключения содержит имя ключа и фразу
`not implemented yet`. Пример:

```text
analysis.formulation is not implemented yet
```

Отказ — в `Project.cpp`, до сборки сетки решателем, чтобы сообщение
не зависело от MFEM.

### Верхний уровень

| Ключ | Почему зарезервирован |
| --- | --- |
| `analysis` | тип прогона и параметры времени |
| `sources` | сигналы и токи временной задачи |
| `magnetic` | связь LLG и внешнее поле |
| `output` | зонды, энергия, ParaView, FFT в S |

`checks.transient` тоже отказ: это не действующая проверка.

Внутри уже существующего `materials[]` отказ на новые поля:

| Поле | Почему |
| --- | --- |
| `sigma` | проводимость, См/м, для `M_sigma` |
| `magnetic` | включает локальный LLG |
| `epsilon` | тензор вместо `epsilon_r` |
| `mu` | тензор вместо `mu_r` |

`epsilon_r` и `mu_r` остаются скалярами. Не начинать принимать тензор
«на будущее» молчаливым игнором.

### Когда частотный этап введёт `analysis`

Допустимы только:

```yaml
analysis:
  type: frequency   # или port
```

- `port` — только спектр порта, без `FullwaveSolver`;
- `frequency` — сегодняшнее поведение (порт и полноволновая задача);
- отсутствие `analysis` — то же, что `frequency`.

Любое другое `type`, а также любой вложенный ключ (`formulation`,
`t_end_s`, `dt_s`, `cfl`, `integrator`, `linear`, `gauss`) — тот же
отказ `not implemented yet`. Не реализовывать `type: transient` в этих PR.

Линейный решатель частотной задачи в YAML не появляется: S считается
MUMPS, как сейчас. Ключ `analysis.linear` зарезервирован под Ньюмарка.

### Секции, которые остаются отказом до отдельного разрешения

Время:

```yaml
analysis:
  type: transient
  formulation: curlcurl_e    # или leapfrog_eb
  t_end_s: 20.0e-9
  dt_s: 1.0e-12              # у leapfrog_eb вместо dt_s может быть cfl
  integrator: {scheme: newmark, beta: 0.25, gamma: 0.5}
  linear: {solver: pcg, preconditioner: ams, rel_tol: 1.0e-10, max_iter: 500}
  gauss: {monitor: true, project_every_steps: 0}
```

`scheme: generalized_alpha` тоже отказ, не запасная реализация.

Источники времени (`sources[]`: `kind: port` с `signal`, `kind: current`)
отклоняются целиком. Частотное возбуждение по-прежнему задаётся тем,
что первый порт в списке — ведущий столбец. Новый способ возбуждения
не добавлять.

Магнетик:

```yaml
materials:
  - attribute: 3
    name: yig
    epsilon_r: 15.0
    magnetic:
      model: llg
      ms_a_m: 1.4e5
      alpha: 1.0e-3
      gamma_rad_s_t: 1.760859e11
      anisotropy: {ku_j_m3: 0.0, axis: [0.0, 0.0, 1.0]}
      m0: [0.0, 0.0, 1.0]
magnetic:
  coupling: {scheme: strang, llg_substeps: auto}
  llg: {scheme: local_midpoint}
  external_field_a_m: [0.0, 0.0, 8.0e4]
```

Правило на будущее, его уже можно записать в сообщение об ошибке, но
не в работающий разбор комбинации: `mu_r` вместе с `magnetic` запрещён,
иначе намагниченность войдёт дважды. Пока отказ даёт само поле
`magnetic`.

Вывод:

```yaml
output:
  every_steps: 50
  paraview: true
  energy: true
  probes:
    - {name: center, at: [0.0, 0.0, 0.05], field: E}
  sparam: {start_hz: 2.0e9, stop_hz: 18.0e9, step_hz: 0.1e9}
```

`checks.transient` (`energy_drift_rel_max`, `gauss_residual_rel_max`) —
отказ. `checks.scattering` остаётся частотной проверкой.

## 4.4. Чего в схеме нет

- Ключ `backend`.
- Сшивка `analysis`, в которой одновременно заданы частота и время.
- Отдельная статическая задача или `frequency.hz: 0` как законный режим.
  Неположительная частота уже обязана падать в решателе
  (`frequency must be positive`). Разбор может отказаться раньше, если
  это не меняет тексты ошибок старых тестов. Старые проекты нулевую
  частоту не подают.
- `divergence_free: false` без заряда — правило будущего источника.
  Сейчас ключа нет.

## 4.5. Проверка отказа

В PR, который добавляет отказ, нужен маленький тест на строку ошибки:
временный YAML с `analysis:` или `magnetic:` даёт ненулевой код и
подстроку `not implemented yet`. Файл не класть в `projects/` и не
регистрировать как `project_*`: это не физический расчёт. Достаточно
вызова `Project` в существующем стиле маленьких тестов либо отдельного
`gtest` без MPI-сетки, если конструктор доходит до отказа до
тяжёлой работы. Если конструктор уже читает сетку раньше новых ключей,
сначала переставить проверку ключей выше загрузки сетки.

Десять боевых `project.yaml` не редактировать.
