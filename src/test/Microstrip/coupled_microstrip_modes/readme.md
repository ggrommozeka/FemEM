# Coupled Microstrip Modes

Тест воспроизводит расчет двух квази-TEM мод симметричной связанной
микрополосковой линии средствами MFEM, PETSc и SLEPc без использования
исполняемого кода OpenParEM.

Исходными данными служат tutorial-файлы OpenParEM:

- `coupled_microstrip.msh` — двумерная сетка Gmsh 2.2;
- `local_materials.txt` — параметры воздуха и подложки;
- `coupled_microstrip_modes.txt` — направления контуров токов проводников.

Расчет выполняется на частоте `40.11 GHz` конечными элементами порядка 4.

## Геометрия и материалы

Расчетная область является поперечным сечением линии в плоскости `xy`.
Распространение волны происходит вдоль оси `z`.

Сетка содержит следующие физические области:

| Атрибут Gmsh | Материал | Относительная проницаемость |
|---:|---|---:|
| 24 | air | 1.0006 |
| 25 | alumina | 9.8 |

Для обоих материалов принимается

\[
\mu_r=1, \qquad \tan\delta=0.
\]

Проводники представлены двумя прямоугольными отверстиями в двумерной
области. Все границы сетки считаются идеальными электрическими проводниками
(PEC): внешняя граница, земля и контуры полосок.

На PEC задаются условия

\[
\mathbf n\times\mathbf E_t=0,
\qquad E_z=0.
\]

## Представление полей

Используется гармоническая зависимость от времени и координаты `z`:

\[
\mathbf E(x,y,z)=
\left(\mathbf E_t(x,y)+\hat{\mathbf z}E_z(x,y)\right)e^{-\gamma z},
\]

где

\[
\gamma=\alpha+j\beta
\]

— комплексная постоянная распространения. Для среды без потерь ожидается
`alpha = 0`.

Поперечное поле `Et` аппроксимируется элементами Неделека:

```text
ND_FECollection(order=4, dimension=2)
```

Продольное поле `Ez` аппроксимируется непрерывными H1-элементами:

```text
H1_FECollection(order=4, dimension=2)
```

Такой выбор обеспечивает корректную тангенциальную непрерывность `Et` и
скалярную непрерывность `Ez`.

## Обобщенная задача на собственные значения

После разделения поля на поперечную и продольную части решается смешанная
задача

\[
A\mathbf x=\lambda B\mathbf x,
\qquad
\mathbf x=
\begin{bmatrix}
\mathbf E_t\\ E_z
\end{bmatrix},
\qquad
\lambda=\gamma^2.
\]

Блочные матрицы имеют вид

\[
A=
\begin{bmatrix}
S_t-k_0^2T_{\varepsilon,t} & 0\\
0 & 0
\end{bmatrix},
\]

\[
B=
\begin{bmatrix}
T_{\mu,t} & G\\
G^T & S_z-k_0^2T_{\varepsilon,z}
\end{bmatrix}.
\]

Здесь

\[
k_0=\frac{2\pi f}{c_0}.
\]

Отдельные формы определены следующим образом:

\[
(S_t)_{ij}=
\int_\Omega
\mu_r^{-1}
(\nabla_t\times\mathbf N_i)
(\nabla_t\times\mathbf N_j)\,d\Omega,
\]

\[
(T_{\varepsilon,t})_{ij}=
\int_\Omega
\varepsilon_r\mathbf N_i\cdot\mathbf N_j\,d\Omega,
\]

\[
(T_{\mu,t})_{ij}=
\int_\Omega
\mu_r^{-1}\mathbf N_i\cdot\mathbf N_j\,d\Omega,
\]

\[
(S_z)_{ij}=
\int_\Omega
\mu_r^{-1}\nabla q_i\cdot\nabla q_j\,d\Omega,
\]

\[
(T_{\varepsilon,z})_{ij}=
\int_\Omega
\varepsilon_r q_iq_j\,d\Omega,
\]

\[
G_{ij}=
\int_\Omega
\mu_r^{-1}\mathbf N_i\cdot\nabla q_j\,d\Omega.
\]

В MFEM им соответствуют:

| Матрица | MFEM integrator |
|---|---|
| `St` | `CurlCurlIntegrator` |
| `Teps` | `VectorFEMassIntegrator` |
| `Tmur` | `VectorFEMassIntegrator` |
| `Sz` | `DiffusionIntegrator` |
| `Tzeps` | `MassIntegrator` |
| `G` | `MixedVectorGradientIntegrator` |

Коэффициент `epsilon_r` задается через `PWConstCoefficient`, поэтому
интегрирование автоматически учитывает границу воздух–подложка.

## Наложение PEC

Essential true DOFs определяются отдельно для ND- и H1-пространств. Условия
накладываются после сборки полных блочных матриц. Это важно, поскольку при
устранении граничных неизвестных должны быть также удалены связи в блоках
`G` и `G^T`.

Вспомогательные диагональные значения исключенных степеней свободы выбираются
так, чтобы соответствующие искусственные собственные значения не попадали в
область поиска физических мод.

## Решение SLEPc

Для распространяющейся моды

\[
\gamma=j\beta,
\qquad
\lambda=-\beta^2.
\]

Поэтому SLEPc ищет отрицательные собственные значения рядом с целевым
значением

\[
\sigma=-\beta_{guess}^2.
\]

Используются:

```text
SlepcEigenSolver::TARGET_REAL
SlepcEigenSolver::SHIFT_INVERT
```

Запрашиваются две физические моды и дополнительные буферные eigenpairs.
После решения вычисляется

\[
\sqrt{-\lambda}=\beta-j\alpha,
\]

а нормированная постоянная распространения равна

\[
n_{eff}=\frac{\beta}{k_0}.
\]

Моды сортируются по `beta/k0`. Для данной симметричной структуры:

- мода с большим `beta/k0` является common/even mode;
- мода с меньшим `beta/k0` является differential/odd mode.

Классификация дополнительно проверяется знаками токов двух проводников.

## Восстановление магнитного поля

После решения eigenproblem известны `Et`, `Ez` и `gamma`. Поперечное магнитное
поле восстанавливается из закона Фарадея в дискретном виде:

\[
jM_t\mathbf H_t=C_zE_z+\gamma Z_t\mathbf E_t.
\]

Матрица массы

\[
(M_t)_{ij}=
\int_\Omega
\omega\mu_0\mu_r\mathbf N_i\cdot\mathbf N_j\,d\Omega
\]

собирается через `VectorFEMassIntegrator`.

Оператор `Cz` представляет повернутый градиент:

\[
C_zE_z=\hat{\mathbf z}\times\nabla_tE_z,
\]

а `Zt` — поворот поперечного поля:

\[
Z_t\mathbf E_t=\hat{\mathbf z}\times\mathbf E_t.
\]

Для поворота используется матрица

\[
R=
\begin{bmatrix}
0 & -1\\
1 & 0
\end{bmatrix}.
\]

Сначала решается вещественная mass-matrix задача для правой части, после чего
применяется множитель

\[
\frac{1}{j}=-j.
\]

Итоговое поле:

\[
\mathbf H_t=-jM_t^{-1}
\left(C_zE_z+\gamma Z_t\mathbf E_t\right).
\]

## Контурные токи

Файл `coupled_microstrip_modes.txt` задает замкнутые пути `i1` и `i2` по
часовой стрелке вокруг левого и правого проводников.

Токи определяются как

\[
I_l=\oint_{C_l}\mathbf H_t\cdot d\mathbf l.
\]

Каждый прямоугольный контур разделен на четыре ориентированных участка:

1. нижняя сторона: слева направо;
2. правая сторона: снизу вверх;
3. верхняя сторона: справа налево;
4. левая сторона: сверху вниз.

Поскольку пути совпадают с границами отверстий сетки, интегралы вычисляются
не выборкой отдельных точек, а непосредственно MFEM boundary quadrature с
`VectorFEDomainLFIntegrator`.

Для common mode токи сонаправлены:

\[
I_1I_2^*>0,
\qquad
I_{common}=I_1+I_2.
\]

Для differential mode токи противоположны:

\[
I_1I_2^*<0,
\qquad
I_{differential}=\frac{I_1-I_2}{2}.
\]

Последнее выражение соответствует line-to-modal преобразованию OpenParEM для
симметричной пары.

## Комплексная мощность

Продольная комплексная мощность вычисляется по вектору Пойнтинга:

\[
P_z=\frac{1}{2}
\int_\Omega
\left(\mathbf E_t\times\mathbf H_t^*\right)
\cdot\hat{\mathbf z}\,d\Omega.
\]

Для полей

\[
\mathbf E_t=\mathbf E_r+j\mathbf E_i,
\qquad
\mathbf H_t=\mathbf H_r+j\mathbf H_i
\]

вещественная и мнимая части имеют вид

\[
\operatorname{Re}P_z=\frac12\int_\Omega
\left(\mathbf E_r\times\mathbf H_r+
\mathbf E_i\times\mathbf H_i\right)\cdot\hat z\,d\Omega,
\]

\[
\operatorname{Im}P_z=\frac12\int_\Omega
\left(\mathbf E_i\times\mathbf H_r-
\mathbf E_r\times\mathbf H_i\right)\cdot\hat z\,d\Omega.
\]

Скалярные cross-product поля проецируются в `L2_FECollection`, после чего
интегрируются по всей области.

В lossless-задаче ожидается

\[
\operatorname{Re}P_z>0,
\qquad
\operatorname{Im}P_z\approx0.
\]

## PI-импеданс

Тест использует power-current определение характеристического импеданса:

\[
Z_{PI}=\frac{2P_z}{II^*}
=\frac{2P_z}{|I|^2}.
\]

Это отношение не зависит от произвольного масштаба собственного вектора:
поле, ток и квадратный корень мощности масштабируются согласованно.

Для lossless-линии ожидается

\[
\operatorname{Im}Z_{PI}\approx0.
\]

Следует отличать modal common/differential impedances от conventional
even/odd impedances отдельных линий:

\[
Z_{even}=2Z_{common},
\qquad
Z_{odd}=\frac{Z_{differential}}{2}.
\]

## Последовательность расчета

Полная последовательность теста:

1. Проверить material- и mode-файлы.
2. Загрузить Gmsh-сетку в `mfem::Mesh`.
3. Проверить атрибуты воздуха и подложки.
4. Разметить ориентированные стороны токовых контуров.
5. Создать `ParMesh`, ND- и H1-пространства порядка 4.
6. Собрать блочные матрицы `A` и `B`.
7. Наложить PEC на ND- и H1-степени свободы.
8. Решить generalized eigenproblem методом shift-invert.
9. Выбрать и отсортировать две квази-TEM моды.
10. Извлечь `Et` и `Ez` из собственных векторов.
11. Восстановить `Ht` решением mass-matrix задачи.
12. Вычислить токи `I1` и `I2` по контурам проводников.
13. Классифицировать common и differential modes.
14. Вычислить комплексную мощность `Pz`.
15. Вычислить modal `ZPI`.
16. Сравнить результаты с эталонами.
17. Сохранить CSV, MFEM GridFunctions и ParaView collection.

## Результаты исходной сетки

На исходной сетке tutorial без адаптивного уточнения получаются примерно
следующие значения:

| Mode | beta/k0 | I1, A | I2, A | Pz, W | ZPI, Ohm |
|---|---:|---:|---:|---:|---:|
| common | 2.95686 | 0.00871875 | 0.00871127 | 0.00447296 | 29.4462 |
| differential | 2.83809 | -0.00946350 | 0.00945425 | 0.00443354 | 99.1064 |

Эталон OpenParEM после адаптивного уточнения:

| Mode | beta/k0 | ZPI, Ohm |
|---|---:|---:|
| common | 2.9418411 | 25.279915 |
| differential | 2.8234839 | 85.127309 |

Разница импедансов связана прежде всего с использованием исходной грубой
сетки. Расчет `beta/k0` менее чувствителен к локальным ошибкам поля около
углов проводников, чем контурный ток и импеданс.

## Выходные файлы

Результаты сохраняются в каталоге `output/` рядом с исходным файлом теста:

```text
output/
  coupled_microstrip_results.csv
  common/
    Et_real.gf
    Et_imag.gf
    Ez_real.gf
    Ez_imag.gf
    Ht_real.gf
    Ht_imag.gf
    meta.txt
    paraview/fields/fields.pvd
  differential/
    Et_real.gf
    Et_imag.gf
    Ez_real.gf
    Ez_imag.gf
    Ht_real.gf
    Ht_imag.gf
    meta.txt
    paraview/fields/fields.pvd
```

CSV содержит:

```text
mode, frequency_GHz, beta, beta_over_k0, alpha,
I1_real, I1_imag, I2_real, I2_imag,
Pz_real, Pz_imag, Zpi_real, Zpi_imag
```

ParaView collection содержит `Et`, `Ez`, `Ht` и атрибут материала.

## Ограничения текущей реализации

- Используется исходная сетка без адаптивного уточнения.
- Токовые пути tutorial совпадают с границами проводников. Произвольные пути,
  проходящие через элементы, потребовали бы point location и отдельного
  одномерного квадратурного алгоритма.
- Восстанавливается `Ht`, достаточное для токов, мощности и PI-импеданса.
  Продольное магнитное поле `Hz` пока не сохраняется.
- Моды классифицируются по `beta/k0` и знакам токов. Для несимметричной линии
  потребуется overlap-based tracking или полное построение матриц `Ti/Tv`.
