# Руководство для агента: частотный решатель и точки расширения

Спецификация для стороннего агента, который будет менять код FemEM.
Текст на русском — это контракт. Идентификаторы C++, файлы, ключи YAML
и имена тестов оставлены по-английски.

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
| [01-scope.md](01-scope.md) | Что делать сейчас и что только заложить |
| [02-current-code.md](02-current-code.md) | Код на сегодняшнем `master` и что переиспользовать |
| [03-architecture.md](03-architecture.md) | Слои, правила зависимостей, эскизы интерфейсов |
| [04-yaml.md](04-yaml.md) | Действующие ключи и зарезервированные секции |
| [05-work-plan.md](05-work-plan.md) | Последовательность небольших PR |
| [06-verification.md](06-verification.md) | Проверка частотных шагов и будущие тесты |
| [07-risks.md](07-risks.md) | Риски, открытые вопросы, глоссарий |
| [08-rules.md](08-rules.md) | Как работать в репозитории |

Порядок работы: `08-rules.md`, затем `01`, `02`, `05`. Архитектуру и YAML
держать открытыми во время правки. Будущие тесты из `06` не писать,
пока владелец отдельно не откроет временную область или LLG.

## English index

The specification is the Russian text. File titles:

1. Scope and non-goals.
2. Current code, verified on master `711ee87`.
3. Target architecture and C++ sketches.
4. YAML schema and reserved keys.
5. Pull-request plan.
6. Verification now, and future tests.
7. Risks, open questions, glossary.
8. Rules of engagement.

Binding choices, also stated in Russian in `01-scope.md`: implement the
frequency-domain refactor only; provision time-domain and local LLG;
MFEM is the only backend; no backend key and no second backend; own
time-integrator interface; HypreAMS inside `MfemBackend`; narrowband
modal ABC first; lift the two-port limit during the frequency-domain
work; do not loosen existing tolerances.
