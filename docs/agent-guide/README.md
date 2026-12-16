# Руководство для агента: одни интерфейсы на три решателя

Спецификация для стороннего агента, который будет менять код FemEM.
Текст на русском — это контракт. Идентификаторы C++, файлы, ключи YAML
и имена тестов оставлены по-английски.

Ожидаемый результат — возможность собирать другие решатели из тех же
интерфейсов. Фаза 1 доделывает частотный МКЭ волнового уравнения и
именно тогда задаёт общую основу. Фаза 2 ставит на неё временной
решатель. Фаза 3 — связку Максвелл + LLG. Фазы 2 и 3 добавляют тонкие
классы решателя, интегратора и связи, а не переделывают слои. Сейчас
реализуется только фаза 1; время и LLG остаются объявлениями.

Проверено по `master` `711ee8774335c2c9ddcc2145a83ce22754fcaf34`
(слияние PR #6). Утверждения об API сверены с архивами, которые
закрепляет [`extern/manifest.py`](../../extern/manifest.py):
MFEM 4.9 (`extern/archives/v4.9.tar.gz`) и PETSc 3.24.5
(`extern/archives/petsc-3.24.5.tar.gz`). Что не удалось исполнить или
открыть, помечено «не проверено исполнением».

Это не копия страницы обсуждения. Страница была входом; расхождения
с сегодняшним кодом исправлены здесь. Если страница и этот каталог
расходятся, выполнять этот каталог.

## Что читать

| Файл | Содержание |
| --- | --- |
| [01-scope.md](01-scope.md) | Три фазы, общая основа, что писать сейчас |
| [02-current-code.md](02-current-code.md) | Код на сегодняшнем `master` и что переиспользовать |
| [03-architecture.md](03-architecture.md) | Слои, матрица повторного использования, эскизы состава |
| [04-yaml.md](04-yaml.md) | Действующие ключи и зарезервированные секции |
| [05-work-plan.md](05-work-plan.md) | Фаза 1 (9 PR) и будущие фазы 2 и 3 |
| [06-verification.md](06-verification.md) | Проверка частотных шагов и будущие тесты |
| [07-risks.md](07-risks.md) | Риски, открытые вопросы, глоссарий |
| [08-rules.md](08-rules.md) | Как работать в репозитории |

Порядок работы: `08-rules.md`, затем `01`, `02`, `05`. Архитектуру и YAML
держать открытыми во время правки. Будущие тесты из `06` не писать,
пока владелец отдельно не откроет временную область или LLG.

## English index

The specification is the Russian text. File titles:

1. Three phases and the shared foundation. Phase 1 is the only work now.
2. Current code, verified on master `711ee87`.
3. Architecture, the interface reuse matrix, and how each solver composes the same interfaces.
4. YAML schema and reserved keys.
5. Phase 1 pull requests, each with a design-for-reuse checklist; phases 2 and 3 marked future.
6. Verification now, and future tests.
7. Risks, open questions, glossary.
8. Rules of engagement, including the stop-and-ask rule when a phase-1 design would force a later change to a shared interface.

Binding choices, also stated in Russian in `01-scope.md`: one interface set for the frequency-domain wave solver, the time-domain solver, and Maxwell+LLG; implement phase 1 only; time-domain and local LLG stay declarations; MFEM is the only backend; no backend key and no second backend; own time-integrator interface; HypreAMS inside `MfemBackend`; narrowband modal ABC first; lift the two-port limit during phase 1; do not loosen existing tolerances.
