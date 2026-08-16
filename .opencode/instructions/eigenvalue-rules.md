# Rules: Eigenvalue Problems (PETSc/SLEPc + MFEM)

## 1. Инициализация стека

Всегда вызывай в `main()` **один раз**, в строгом порядке:

```cpp
MPI_Init(&argc, &argv);
Hypre::Init();
MFEMInitializeSlepc();
// ... все тесты/вычисления ...
MFEMFinalizeSlepc();
MPI_Finalize();
```

**Никогда** не вызывай `Hypre::Init()` / `MFEMInitializeSlepc()` в каждом тесте
отдельно — это приводит к гонке и битому состоянию PETSc при исключениях.

## 2. Конвертация HypreParMatrix → PetscParMatrix

Каждый вызов `PetscParMatrix(HypreParMatrix*)` проходит через
`MatCreateFromParCSR`. Этот вызов **требует** корректно инициализированного
Hypre (`Hypre::Init()`). Если видишь ошибку `HYPRE_IJMatrixCreate error code 1` —
первым делом проверяй что `Hypre::Init()` вызван до создания матрицы.

## 3. Блочные матрицы для SLEPc

Для complex eigenvalue problems используй **только** подход через
`MatCreateNest` + `PetscParMatrix(Mat)`:

```cpp
// Конвертируем каждый блок отдельно
PetscParMatrix pK(K);   // default PETSC_MATAIJ
Mat raw_K = pK;

// Собираем блоки в MATNEST
Mat blocks[4] = {raw_K, NULL, NULL, raw_K};
Mat nest;
MatCreateNest(comm, 2, NULL, 2, NULL, blocks, &nest);

// Оборачиваем MATNEST напрямую
PetscParMatrix *pA = new PetscParMatrix(nest);
```

**Не используй** `HypreParMatrixFromBlocks` — он deprecated и может
конфликтовать с PETSc-конверсией.

**Не используй** `Operator::PETSC_MATSHELL` для блоков внутри `MatCreateNest` —
вызывает SEGV.

**Не используй** `MatConvert(MATSAME)` для копирования MATNEST —
не поддерживается корректно.

## 4. Исключения в GTest

GTest ловит C++ исключения. Если `MFEMFinalizeSlepc()` находится **после**
строки, которая может бросить исключение — он не вызовется. PETSc останется
в битом состоянии и сломает последующие тесты.

Решение: `MFEMInitializeSlepc()` / `MFEMFinalizeSlepc()` — только в `main()`.

## 5. Порядок вызова операторов

```cpp
ParSesquilinearForm a(fespace, conv);
a.AddDomainIntegrator(...);
a.Assemble();
a.real().EliminateEssentialBCDiag(...);
a.imag().EliminateEssentialBCDiag(...);
a.Finalize();

HypreParMatrix *K = a.real().ParallelAssemble();  // после Finalize()
```

`ParallelAssemble()` должен вызываться **после** `Finalize()`, иначе
матрица может оказаться неполной.

## 6. Диагностика

Если eigenvalue solver падает:

1. Проверь `Hypre::Init()` в `main()`
2. Проверь что `ParallelAssemble()` вызван после `Finalize()`
3. Проверь что `bdr_attributes` mesh непустые
4. Запусти тест **отдельно** (`--gtest_filter=...`) чтобы исключить
   влияние других тестов на состояние PETSc
5. Сравни с working standalone test — создай минимальный reproducer
