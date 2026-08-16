/*! \file deepwiki-routing.md
*   \brief Правила роутинга запросов по стеку проекта через DeepWiki MCP
*          для всех режимов (plan, build, и др.).
*/

## DeepWiki MCP для стека проекта

При вопросах об API, ошибках, или реализации библиотек из таблицы ниже
использовать DeepWiki MCP
(инструменты `deepwiki_ask_question`, `deepwiki_read_wiki_contents`,
`deepwiki_read_wiki_structure`).

| Библиотека   | Репозиторий DeepWiki                |
|--------------|--------------------------------------|
| MFEM         | `mfem/mfem`                          |
| PETSc        | `petsc/petsc`                        |
| SLEPc        | `slepc/slepc`                        |
| GoogleTest   | `google/googletest`                  |
| OpenParEM    | `OpenParEM/OpenParEM`                |
| HYPRE        | `hypre-space/hypre`                  |
| METIS        | `KarypisLab/METIS`                   |
| ParMETIS     | `KarypisLab/ParMETIS`                |
| OpenBLAS     | `OpenMathLib/OpenBLAS`               |
| ScaLAPACK    | `Reference-ScaLAPACK/scalapack`      |

### Правила роутинга

1. **Запрос по API/функции библиотеки** — использовать
   `deepwiki_ask_question` с указанием `repoName` из таблицы выше.
2. **Ошибка компиляции/линковки** — `deepwiki_ask_question` с полным
   текстом ошибки + название библиотеки.
3. **Документация модуля** — `deepwiki_read_wiki_contents`.
4. **Навигация по темам** — `deepwiki_read_wiki_structure`.
5. **Неизвестная библиотека** — уточнить у пользователя.
6. **DeepWiki не справился** — `websearch` как крайний fallback.

### Fallback

Если DeepWiki MCP не дал полезного результата для заданного репозитория —
**только тогда** выполнять поиск по исходным кодам библиотеки
(grep/glob/read установленных хедеров).
Не использовать поиск по исходным кодам как первичный источник —
сначала DeepWiki, потом fallback.

### Что НЕ роутится через DeepWiki

Код внутри workspace (`src/`, `scripts/`, `.opencode/`) — только
локальные инструменты (grep, glob, read).

### DeepWiki Tool Selection

| Запрос | Инструмент |
|--------|------------|
| "Как работает X?", "Что делает Y?", ошибка | `deepwiki_ask_question` |
| "Покажи доку по X", "Опиши модуль Y" | `deepwiki_read_wiki_contents` |
| "Какие темы есть по X?", навигация | `deepwiki_read_wiki_structure` |
