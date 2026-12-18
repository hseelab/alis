<!-- {% raw %} -->
# ALiS 레퍼런스 매뉴얼

[English](manual.en.md) | 한국어

> 이 한국어판이 정본이며, 영문판은 번역본입니다.

본 문서는 ALiS와 같은 Artistic License 2.0에 따라 배포됩니다 ([LICENSE](https://github.com/hseelab/alis/blob/master/LICENSE)).

**ALiS**는 **A** **Li**ght **S**imulator의 약자로, FDTD (finite-difference time-domain) 시뮬레이션을 위한 C 언어 라이브러리이다. 이 문서는 ALiS 라이브러리를 사용하여 시뮬레이션을 수행하기 위한 C 소스 파일의 문법을 설명한다.

표기 규칙은 다음과 같다.

- 함수 형식에서 소문자로 시작하는 이름(`x`, `dt`, `filename`)은 수치 또는 문자열 변수를, 대문자로 시작하는 이름(`World`, `Dom`)은 구조체 변수 또는 구조체 포인터 변수를 나타낸다.
- `filename...`과 같이 이름 뒤에 `...`이 붙은 인자는 문자열이며, `printf()`와 같이 `%s`, `%d`, `%f` 등의 형식 문자열과 그에 대응하는 인자를 이어서 쓸 수 있다.
- 물질 선언 부분을 제외한 모든 수치는 [natural unit system](#a1-natural-unit-system)으로 나타낸 값이다.

## 목차

1. [Creating world](#1-creating-world)
2. [Putting objects](#2-putting-objects)
3. [Exciting sources](#3-exciting-sources)
4. [Being propagated](#4-being-propagated)
5. [Extracting outputs](#5-extracting-outputs)
- 부록: [Natural unit system](#a1-natural-unit-system), [Dispersion models](#a2-dispersion-models), [Grid specification](#a3-grid-specification)

## 1. Creating world

ALiS에서 `world`는 계산 구조와 계산 결과를 저장하는 `struct world` 구조체를 가리키는 **구조체 포인터**이며, 계산마다 하나의 `world`가 필요하다. 보통 한 소스 파일에서 하나의 `world`를 만들어 계산하지만, 여러 개의 `world`를 만들어 동시에 계산하는 것도 가능하다. `world`를 생성하려면 먼저 `dom`, `res`, `sur` 세 가지 구조체를 만들어야 한다. 구조체를 만들 때에는 C 언어 문법에 따라 뒤쪽 변수를 생략할 수 있다.

### 1-1. 계산 영역 (domain)

계산 영역(calculation domain)을 지정하는 `dom` 구조체는 다음과 같이 만든다.

```c
dom Dom = {{xmax}, {ymax}, {zmin, zmax}};
dom Dom = {{xmin, xmax}, {ymin, ymax}, {zmin, zmax}};
```

첫 번째 줄과 같이 $x_\mathrm{min}$ 등을 생략하면 $x_\mathrm{min}=-x_\mathrm{max}$ 등으로 설정된다. 2D 계산을 할 때에는 $x$나 $z$ 방향보다 다음과 같이 $y$ 방향의 크기를 0으로 설정하는 것이 계산 속도 면에서 유리하다.

```c
dom Dom = {{xmin, xmax}, {0}, {zmin, zmax}};
```

### 1-2. 해상도 (resolution)

계산의 해상도(resolution)를 지정하는 `res` 구조체는 다음과 같이 만든다.

```c
res Res = {dt, {dx}};
res Res = {dt, {dx}, {hc}};
res Res = {dt, {dx, dy, dz}, {hc, nsub}};
res Res = {dt, {dx, dy, dz}, {hc}, {{xmag, xmin, xmax}, ...}};
```

각 변수의 의미는 다음과 같다.

- `dt`: 시간 분해능.
- `dx`, `dy`, `dz`: 공간 분해능. `dy`와 `dz`를 생략하면 $dx=dy=dz$.
- `hc`: 플랑크 상수와 광속의 곱을 $1\,\mathrm{eV}$로 나눈 값, 즉 광자 에너지가 $1\,\mathrm{eV}$인 빛의 파장을 코드에서 쓰는 길이 단위로 나타낸 값. 길이 단위로 $\mathrm{nm}$를 쓰면 $hc=1240$, $\mu\mathrm{m}$를 쓰면 $hc=1.24$.
- `nsub`: subgrid average를 위해 $x$, $y$, $z$ 각 방향으로 나눌 개수. 생략하면 계산에 dielectric 물질만 있는 경우 12, dispersive 물질이 포함된 경우 1.
- `xmag`, `xmin`, `xmax`: non-uniform grid 설정. `xmag`는 정수이며, $x_\mathrm{min}$과 $x_\mathrm{max}$ 사이를 제외한 바깥 영역의 $x$ 방향 격자 크기를 $x_\mathrm{mag}$배로 키운다. 즉, 바깥 영역에서는 성긴 해상도를 사용한다. $x_\mathrm{min}\le 0$, $x_\mathrm{max}\ge 0$이어야 한다.

`hc`는 `Ag`, `Al` 등 미리 선언된 dispersive 물질의 진동수($h^{-1}\,\mathrm{eV}$ 단위)를 코드의 단위로 환산하는 데 필요하다. 미리 선언된 물질을 사용하지 않는 dielectric 계산에서는 생략해도 된다.

### 1-3. 경계 조건 (surface)

경계 조건(boundary condition)을 지정하는 `sur` 구조체는 다음과 같이 만든다.

```c
sur Sur = {{xmin, xmax}, {ymin, ymax}, {zmin, zmax}};
sur Sur = {{PBC, 2*PI/kx}, {PBC, 2*PI/ky}, {zmin, zmax}};
sur Sur = {{xmin, xmax}, {ymin, ymax}, {zmin, zmax}, {npml}};
sur Sur = {{xmin, xmax}, {ymin, ymax}, {zmin, zmax}, {npml, smax, kmax, amax, ms, ma}};
```

$x_\mathrm{min}$, $x_\mathrm{max}$, $y_\mathrm{min}$, $y_\mathrm{max}$, $z_\mathrm{min}$, $z_\mathrm{max}$ 자리에 쓸 수 있는 값은 다음과 같다.

- `PEC`: perfect electric conductor 경계 조건.
- `PML`: perfectly matched layer 흡수 경계 조건. 적용하면 계산 공간이 PML 두께만큼 자동으로 확장되므로, `dom` 구조체를 만들 때 PML 두께를 따로 고려하지 않아도 된다.
- `SYM`: symmetry 조건으로, `min` 경계에서만 선택할 수 있다. 이 조건을 선택하면 `dom`에서 지정한 $x_\mathrm{min}$ 등은 무시되고 자동으로 $x_\mathrm{min}=-x_\mathrm{max}$ 등으로 설정된다. 실제 계산은 해당 방향 좌표가 0보다 큰 영역에서만 이루어진다.
- `PBC`: periodic boundary condition. `min` 경계를 `PBC`로 하고 `max` 경계를 생략하면 단순 주기 경계 조건이, `max` 경계에 $2\pi/k$ 값을 적으면 $k$를 Bloch vector로 하는 Bloch 경계 조건이 적용된다. Bloch 경계 조건에서는 전기장과 자기장이 모두 복소수가 되므로 계산 시간이 두 배로 늘어난다.
- `BBC`: Bloch boundary condition. 기본적으로 `PBC`와 같지만, `max` 경계를 생략해도 Bloch 경계 조건이 강제로 적용된다. 즉, 전기장과 자기장을 복소수로 취급한다.

나머지 변수는 PML 설정이며, 생략하면 기본값이 사용된다.

- `npml`: FDTD 격자 단위로 나타낸 PML 두께. 기본값은 12.
- `smax`, `kmax`, `amax`, `ms`, `ma`: CPML 변수 $\sigma_\mathrm{max}$, $\kappa_\mathrm{max}$, $\alpha_\mathrm{max}$, $m_\sigma$, $m_\alpha$. 기본값은 각각 1, 1, 0, 3.5, 1이며, `npml`이 24 이상이면 $\kappa_\mathrm{max}=10$, $\alpha_\mathrm{max}=0.01$이 기본값이 된다.

### 1-4. world 생성

계산 공간인 `world`는 `createWorld()` 함수로 생성한다. `id_string...`은 계산을 나타내는 고유 문자열로, 이 계산이 만드는 모든 결과 파일 이름 앞에 자동으로 붙는다.

```c
world World = createWorld(Dom, Res, Sur, id_string...);
```

`cloneWorld()` 함수를 사용하면 이미 생성된 `world`와 같은 계산 공간을 추가로 만들 수 있다. 뒤에 설명할 `putObjects()` 함수 등으로 `World`에 구조를 넣은 다음 `cloneWorld()`를 호출하면 물질 구조까지 그대로 복사된다.

```c
world Second_World = cloneWorld(World);
```

생성된 `World`는 다음 멤버 변수를 가지며, 구조체 포인터의 멤버에 접근하는 `->` 연산자로 참조할 수 있다.

- `dt`, `dx`, `dy`, `dz`: 시간 및 공간 분해능
- `xSize`, `ySize`, `zSize`, `xyArea`, `xzArea`, `yzArea`
- `xMin`, `xMax`, `yMin`, `yMax`, `zMin`, `zMax`: PML을 제외한 계산 영역
- `xMIN`, `xMAX`, `yMIN`, `yMAX`, `zMIN`, `zMAX`: PML을 포함한 계산 영역
- `iMin`, `iMax`, `jMin`, `jMax`, `kMin`, `kMax`: PML을 제외한 계산 영역 (FDTD 격자 단위)
- `iMIN`, `iMAX`, `jMIN`, `jMAX`, `kMIN`, `kMAX`: PML을 포함한 계산 영역 (FDTD 격자 단위)
- `E->x[i][j][k]`, `E->y[i][j][k]`, `E->z[i][j][k]`: $(i,j,k)$에서의 전기장 성분
- `H->x[i][j][k]`, `H->y[i][j][k]`, `H->z[i][j][k]`: $(i,j,k)$에서의 자기장 성분

### 1-5. world 초기화 및 삭제

다음 함수는 `World`의 모든 source를 삭제하고 field 값을 0으로 초기화한다.

```c
void rebootWorld(World);
```

다음 함수는 생성된 `World`를 메모리에서 완전히 삭제한다.

```c
void deleteWorld(World);
void deleteCloneWorld(World);
```

## 2. Putting objects

물질을 나타내는 구조체 `matter`와 물체를 나타내는 구조체 `object`를 짝지어 `world`에 넣는 방식으로 계산 구조를 설정한다.

### 2-1. 물질 (matter)

Non-dispersive 물질은 `n()` 매크로 함수로 생성한다. 예를 들어 굴절률이 1.4인 물질은 `n(1.4)`로 만든다. `Air`, `Vacuum`($=$ `n(1)`)과 perfect metal `PM`($n=\infty$)은 미리 정의된 이름을 사용할 수 있다.

- Perfect metal: `PM`
- Dielectric: `Air`, `Vacuum`, `n(n)`
- 손실 매질: `nk(n, k, f)`

`nk(n, k, f)`는 광자 에너지 $f$에서 복소 굴절률 $n + ik$를 갖는 물질을 만든다. $\varepsilon_\infty = n^2 - k^2$에 전도도 $\sigma = 2nkf$인 conductivity pole을 더한 것으로, 단일 파장 계산에서 금속이나 흡수 매질을 간단히 나타낼 때 쓴다. 다른 물질 선언과 마찬가지로 $f$는 $\mathrm{eV}$ 단위의 광자 에너지로 적는다. 예를 들어 파장 $450\,\mathrm{nm}$에서는 `nk(2.46, 0.045, 1240./450)`처럼 쓴다.

Dispersive 물질은 conductivity, Drude, Lorentz, critical-points 모델과 그 조합을 지원하며, 다음 물질이 `alis_m.h` 파일에 미리 선언되어 있다.

- `Ag`, `Al`, `Au`, `Cr`, `Cu`, `Ni`, `Ti`, `Pd`, `Pt`, `Si`, `aSi`, `Ge`
- `oCdS`, `eCdS`: CdS의 ordinary 및 extraordinary 성분 ($400$–$1040\,\mathrm{nm}$, S. Ninomiya and S. Adachi, J. Appl. Phys. **78**, 1183 (1995))

미리 선언된 금속과 반도체는 CRC Handbook of Chemistry & Physics (2006) 및 Johnson and Christy, Phys. Rev. B **6**, 4370 (1972)의 데이터를 $400$–$2000\,\mathrm{nm}$ 구간에서 fitting한 결과를 사용한다. 대신 $250$–$750\,\mathrm{nm}$ 구간에서 fitting한 결과를 쓰려면 `#include <alis_c.h>` 앞에 다음 구문으로 `NUV`를 정의한다.

```c
#define NUV
```

미리 선언되지 않은 dispersive 물질을 직접 fitting하여 쓸 때에는 다음 형식으로 새 `matter`를 정의한다. 각 pole의 변수 개수에 따라 사용되는 [dispersion model](#a2-dispersion-models)이 달라지며, 종류에 관계없이 최대 6개의 pole을 지원한다. 진동수와 감쇠율은 코드의 natural unit이 아니라 $h^{-1}\,\mathrm{eV}$ 단위로 입력한다. 피팅에는 [`dffit.ipynb`](https://github.com/hseelab/alis/blob/master/tools/dffit.ipynb)를 사용할 수 있다.

```c
matter Matter = {{eps}, {First_Pole, Second_Pole, ...}};
matter Birefringent_Matter = {{eps_x, eps_y, eps_z}, {First_Pole_x, First_Pole_y, First_Pole_z, ...}};
matter Drude_Matter = {{eps}, {{w1, r1}, ...}};
matter Drude_Lorentz_Matter = {{eps}, {{w1, r1}, {w2, r2, f2}, {w3, r3, f3}, ...}};
matter Drude_CP_Matter = {{eps}, {{w1, r1}, {w2, r2, f2, g2}, {w3, r3, f3, g3}, ...}};
matter Birefringent_Lorentz_Matter = {{eps_x, eps_y, eps_z}, {{wx, rx, fx}, {wy, ry, fy}, {wz, rz, fz}}};
```

여기서 `eps`는 $\varepsilon_\infty$, `w`, `r`, `f`, `g`는 각각 pole의 $\omega_i$, $\gamma_i$, $f_i$, $g_i$이다.

### 2-2. 물체 (object)

물체는 모양(`shape`)과 위치 및 크기로 구성된다. 사용할 수 있는 기본 모양은 다음과 같다.

- `Box`, `Ball`, `Diamond`, `RodX`, `RodY`, `RodZ`, `BiconeX`, `BiconeY`, `BiconeZ`
- `DRodX`, `DRodY`, `DRodZ`, `HRodXY`, `HRodXZ`, `HRodYZ`, `HRodYX`, `HRodZX`, `HRodZY`

위치와 크기를 지정하는 방법은 두 가지이다. 하나는 중심 위치 $(x, y, z)$와 반경 $r$을 쓰는 방법이고, 다른 하나는 물체가 내접하는 영역 $x_\mathrm{min}$, $x_\mathrm{max}$, $y_\mathrm{min}$, $y_\mathrm{max}$, $z_\mathrm{min}$, $z_\mathrm{max}$를 쓰는 방법이다.

```c
object New_Object = {shape, {{x, y, z}, {r}}};
object New_Object = {shape, {{x, y, z}, {rx, ry, rz}}};
object New_Object = {shape, {{xmin, xmax}, {ymin, ymax}, {zmin, zmax}}};
```

다른 물체를 사용하여 교집합(`Intersection`), 합집합(`Combination`), 차집합(`Difference`), 평행이동(`Translation`), 회전(`Rotation`), 격자(`CLatticeX`, `CLatticeY`, `CLatticeZ`, `Lattice`, `DLattice`) 등의 합성 물체를 만들 수 있다.

```c
object New_Object = {Intersection, {n}, objects {First_Object, Second_Object, ...}};
object New_Object = {Combination, {n}, objects {First_Object, Second_Object, ...}};
object New_Object = {Difference, {n}, objects {First_Object, Second_Object, ...}};
object New_Object = {Translation, {x, y, z}, objects {Old_Object}};
object New_Object = {Rotation, {{theta_x, theta_y, theta_z}, {x, y, z}}, objects {Old_Object}};
object New_Object = {CLatticeX, {{n}, {y, z}}, objects {Old_Object}};
object New_Object = {CLatticeY, {{n}, {x, z}}, objects {Old_Object}};
object New_Object = {CLatticeZ, {{n}, {x, y}}, objects {Old_Object}};
object New_Object = {Lattice, {{ax, nx}, {ay, ny}, {az, nz}}, objects {Old_Object}};
object New_Object = {DLattice, {{ax, nx}, {ay, ny}, {az, nz}}, objects {Old_Object}};
```

`Intersection`, `Combination`, `Difference`에서 `n`은 합성할 물체의 개수이다. `objects` 키워드는 뒤따르는 중괄호 부분을 `object` 배열로 캐스팅하는 `(object[])`의 매크로로, C99의 복합 상수(compound literal)를 만든다. `Lattice`와 `DLattice`의 `Old_Object`에는 기본 모양 물체만 쓸 수 있지만, 그 외의 합성 물체에서는 `Old_Object` 자리에 다른 합성 물체를 쓸 수 있다. 따라서 여러 번 중첩하여 물체를 합성할 수 있다.

예제 1) 단일 셀 결함이 있는 삼각 격자 광결정 슬랩

```c
object PhC =
    {Difference, {2}, objects {
        {Box, {{-INF, INF}, {-INF, INF}, {-100, 100}}},
        {Difference, {2}, objects {
            {DLattice, {{500, 9}, {500*sqrtf(3), 5}}, objects {
                {RodZ, {{-175, 175}, {-175, 175}, {-INF, INF}}},
            }},
            {RodZ, {{175, 175}, {-175, 175}, {-INF, INF}}},
        }},
    }};
```

많은 물체를 합성해야 할 때에는 목록을 하나씩 적는 대신 미리 `object` 배열을 만들어 사용할 수 있다.

예제 2) 주기 `p`, 깊이 `d`인 bull's eye

```c
object Ring[15], Disk[15][2];
for (int n=0; n<15; n++) {
    Disk[n][0] = (object) {RodZ, {{-p*(n+0.25), p*(n+0.25)}, {-p*(n+0.25), p*(n+0.25)}, {0, d}}};
    Disk[n][1] = (object) {RodZ, {{-p*(n-0.25), p*(n-0.25)}, {-p*(n-0.25), p*(n-0.25)}, {0, d}}};
    Ring[n] = (object) {Difference, {2}, Disk[n]};
}
object BullsEye = {Combination, {15}, Ring};
```

이때 복합 상수의 기억 수명(storage duration)에 주의해야 한다. 다음은 잘못된 예이다. `for` 문 안에서 `objects {...}`로 만든 두 `RodZ` 물체의 수명은 `for` 문의 블록이 끝날 때까지이다. 따라서 `for` 문이 끝나면 이 물체들은 메모리에서 사라지고, `BullsEye`를 정의할 때 `Ring[n]`은 이미 해제된 위치를 참조하게 된다. 이를 피하려면 앞의 예제처럼 사용할 물체를 모두 `for` 문 밖에서 선언해야 한다.

예제 3) 잘못된 예

```c
object Ring[15];
for (int n=0; n<15; n++) {
    Ring[n] = (object)
        {Difference, {2}, objects {
            {RodZ, {{-p*(n+0.25), p*(n+0.25)}, {-p*(n+0.25), p*(n+0.25)}, {0, d}}},
            {RodZ, {{-p*(n-0.25), p*(n-0.25)}, {-p*(n-0.25), p*(n-0.25)}, {0, d}}}
        }};
}
object BullsEye = {Combination, {15}, Ring};
```

### 2-3. world에 넣기

생성한 물질(`matter`)과 물체(`object`)를 `World`에 넣으려면 `putObjects()` 함수를 사용한다. 마지막 인자는 background 물질이며, 물체가 서로 겹치면 앞에 적은 물체가 우선한다. `putObjects()`는 하나의 `world`에 대해 한 번만 호출할 수 있다.

```c
void putObjects(World, First_Matter, First_Object, ..., Background_Matter);
```

물체가 매우 많으면 물질과 물체를 각각 배열로 만들어 `putObjects()` 대신 `putObjectArray()`로 넣을 수 있다. 이때 `matter[]` 배열과 `object[]` 배열은 길이가 같아야 하며, background 물질에 대응하는 `object[]`의 마지막 원소는 선언되지 않았거나 `{NULL}`이어야 한다.

```c
void putObjectArray(World, Matter_Array[], Object_Array[]);
```

ALiS는 auxiliary differential equation (ADE) 방법으로 dispersive 물질을 계산한다. 이때 전체 계산 공간이 아니라, 각 물질로 된 물체가 내접하는 가장 작은 직육면체 내부에서만 ADE 계산을 수행한다. 따라서 같은 dispersive 물질로 된 물체가 여럿 있을 때, 물체들이 서로 멀리 떨어져 있으면 각각 별도의 `object`로 넣는 것이 유리하고, 내접 직육면체가 서로 겹치면 `Combination`으로 하나의 `object`로 묶어 넣는 것이 속도 면에서 유리하다.

### 2-4. 계산 구조 초기화

다음 함수는 `World`의 계산 구조를 초기화한다. 즉, 넣었던 물질과 물체 정보가 모두 삭제된다.

```c
void removeObjects(World);
```

## 3. Exciting sources

계산 구조를 설정한 다음 아래 함수로 source를 설정하면, 뒤에 설명할 `updateE(World)`와 `updateH(World)` 함수가 실행될 때 `World`에 source가 자동으로 인가된다. source를 설정하면 다음 멤버 변수를 추가로 사용할 수 있다.

- `T`: 마지막으로 인가한 source의 한 주기에 해당하는 time step 수
- `N`: 모든 `Pulse` 타입 source의 인가가 끝날 때까지 필요한 time step 수

### 3-1. Point dipole

$(x, y, z)$ 위치에 point dipole을 인가할 때에는 다음 함수를 사용한다.

```c
void pointDipole(World, field, x, y, z, waveform, lambda, dlambda, amplitude, phase);
```

- `field`: source를 인가할 field 성분. `Ex`, `Ey`, `Ez`, `Hx`, `Hy`, `Hz` 중 하나.
- `waveform`: `Sine` 또는 `Pulse`.
- `lambda`: source의 중심 파장 $\lambda$.
- `dlambda`: `Pulse`이면 선폭 $\Delta\lambda$, `Sine`이면 turn-on 시간(주기 수). 예를 들어 `Sine`에 10을 주면 10주기 동안 서서히 켜져 최대 진폭에 도달한다.
- `amplitude`, `phase`: 생략 가능하며 기본값은 각각 1과 0. `phase`는 도(degree) 단위.

### 3-2. Planewave

Polar angle $\theta$, azimuthal angle $\phi$ 방향에서 입사하는 평면파를 인가할 때에는 다음 함수를 사용한다.

```c
void planewave(World, Dom, polarization, theta, phi, waveform, lambda, dlambda, amplitude, phase);
```

- `Dom`: total-field scattered-field (TFSF) 방법의 total-field 영역. 전체 계산 공간을 total-field 영역으로 하려면 `World`를 만들 때 쓴 `Dom`을 그대로 쓰면 된다.
- `polarization`: `Ppol` 또는 `Spol`.
- `theta`, `phi`: 도(degree) 단위. Background 물질이 `Air`가 아닐 때에도 `theta`는 매질 안이 아니라 공기 중에서의 각도이다.
- 나머지 변수는 `pointDipole()`과 같다.

### 3-3. Focused beam

$(x, y, z)$를 초점으로 하는 focused beam을 인가할 때에는 다음 함수를 사용한다. 현재는 $z$축에 평행하게 진행하는 빔만 지원한다.

```c
void focusedBeam(World, Dom, field, x, y, z, theta, waveform, lambda, dlambda, spotsize, amplitude, phase);
```

- `field`: `Ex` 또는 `Ey`.
- `theta`: 0이면 위에서, 180이면 아래에서 입사.
- `Dom`: `planewave()`와 같이 TFSF 영역을 지정.
- `spotsize`: 빔 반경을 파장으로 나눈 값.
- 나머지 변수는 `pointDipole()`과 같다.

### 3-4. Source 초기화

다음 함수는 `pointDipole()`, `planewave()` 등으로 설정한 source를 `World`에서 모두 삭제한다.

```c
void removeSources(World);
```

## 4. Being propagated

### 4-1. Field update

시뮬레이션을 시간 $t = N\,dt$만큼 진행하려면 `updateH(World)`와 `updateE(World)`를 $N$번 실행해야 하며, 보통 다음과 같이 `for` 문을 쓴다.

```c
for (int n=1; timer(n, N, string); n++) {
    updateH(W);
    /* Output statements ... */
    updateE(W);
    /* Output statements ... */
}
```

`n`은 현재 time step, `N`은 진행할 총 time step 수, `W`는 진행할 `world`이다. `timer(n, N, string)`은 `for` 문 안에서 `n <= N`과 같은 역할을 하면서, `string`과 함께 현재 진행 시간과 예상 소요 시간을 `stdout`으로 출력한다. `string`에는 시뮬레이션을 식별할 문자열을 적으며, `World->ID`를 쓰면 편리하다. 생략할 수도 있다.

## 5. Extracting outputs

출력 함수는 기본 출력 함수와 `slice` 함수로 나뉜다. 모든 출력 함수의 `field` 인자에는 다음 값 중 하나를 쓸 수 있다.

- Refractive index: `RI`, `LogRI`, `ContourRI`
- Basic fields: `Ex`, `Ey`, `Ez`, `Hx`, `Hy`, `Hz`, `Jx`, `Jy`, `Jz`, `iEx`, `iEy`, `iEz`, `iHx`, `iHy`, `iHz`
- Energy density: `EE`, `UE`, `HH`, `UH`, `U`, `LogEE`, `LogUE`, `LogHH`, `LogUH`, `LogU`
- Energy flux: `Sx`, `Sy`, `Sz`, `ExHy`, `ExHz`, `EyHz`, `EyHx`, `EzHx`, `EzHy`, `JE`, `LogJE`
- Optical force: `Fx`, `Fy`, `Fz`, `Txx`, `Txy`, `Txz`, `Tyx`, `Tyy`, `Tyz`, `Tzx`, `Tzy`, `Tzz`
- Charge density: `DivE`

TFSF 방법으로 계산하는 경우 다음 값을 추가로 쓸 수 있다.

- Scattered fields: `ScEx`, `ScEy`, `ScEz`, `ScEE`

### 5-1. Simple output functions

다음 함수는 `field` 값을 계산하여 그 숫자를 반환한다.

```c
float get(World, field, x, y, z);
float worldMax(World, field);
float worldSum(World, field);
float poyntingX(World, x);
float poyntingY(World, y);
float poyntingZ(World, z);
float poyntingIn(World, xmin, xmax, ymin, ymax, zmin, zmax);
float poyntingOut(World, xmin, xmax, ymin, ymax, zmin, zmax);
float objectAbsorption(World, Object);
```

`poyntingX()`, `poyntingY()`, `poyntingZ()`에는 나머지 두 좌표축의 범위를 추가로 지정할 수 있다.

```c
float poyntingX(World, x, ymin, ymax, zmin, zmax);
float poyntingY(World, y, xmin, xmax, zmin, zmax);
float poyntingZ(World, z, xmin, xmax, ymin, ymax);
```

다음 함수는 위 함수로 얻은 값을 가공하여 파일로 기록한다.

```c
void writeTxt(World, filename..., output_string...);
void writeRow(World, filename..., f1, f2, f3, ...);
void writeSpectrum(World, ntotal, lambda_min, lambda_max, filename..., f1, f2, f3, ...);
```

다음 함수는 셸 명령 `command_string`을 실행한다. `writeTxt()` 등으로 만든 파일을 셸 명령으로 가공할 때 사용한다.

```c
void exec(command_string...);
```

예제)

```c
writeRow(World, "-time", World->t, get(World, Hz, 10, 10, 20));
writeSpectrum(World, 65536, 200, 2000, "-freq", get(World, Hz, 10, 10, 20));
```

### 5-2. Slice output functions

`slice`는 다양한 출력을 위한 구조체 포인터로, `world`의 일부를 잘라낸 것으로 이해할 수 있다. 다음 함수로 생성하며, 한 방향 크기가 0이면 2차원, 두 방향 크기가 0이면 1차원 `slice`가 된다.

```c
slice Slice = createSlice(World, xmin, xmax, ymin, ymax, zmin, zmax);
slice Slice = createSliceX(World, y, z);
slice Slice = createSliceY(World, x, z);
slice Slice = createSliceZ(World, x, y);
slice Slice = createSliceXY(World, z);
slice Slice = createSliceXZ(World, y);
slice Slice = createSliceYZ(World, x);
```

다음 함수는 `slice` 안에서 `field`의 최댓값 또는 총합을 반환한다.

```c
float sliceMax(World, field, Slice);
float sliceSum(World, field, Slice);
```

다음 함수는 `slice`를 파일로 저장한다. `filename...`의 `%%`는 자동으로 `field_name-slice_name`으로 치환된다. `field`가 `RI`, `LogRI`, `ContourRI` 중 하나이면 `n`을 생략해야 하며, 그 외에는 함수가 실행될 때마다 `filename...` 뒤에 0부터 1씩 증가하는 번호가 붙는다.

```c
void sliceSnap(World, field, Slice, n, filetype, filename...);
void sliceTimeAvg(World, field, Slice, n, filetype, filename...);
void sliceFreqDom(World, field, Slice, n, lambda, filetype, filename...);
```

`filetype`에 `h5`를 쓰면 HDF5 형식으로, `txt`를 쓰면 plain text 파일로, `png(colormap, fnorm)`을 쓰면 PNG 그림 파일로 저장된다. PNG로 저장할 때 쓸 수 있는 `colormap`은 다음과 같으며, `fnorm`은 normalization factor이다.

- Field amplitude: `dkbr`, `dkrb`
- Field intensity: `gray`, `red`, `blue`, `hot`, `hsv`, `jet`

예제)

```c
slice XY = createSliceXY(World, 0);
...
/* main loop */
    ...
    sliceTimeAvg(World, Ez, XY, World->T, h5, "/%%/");
    sliceSnap(World, Ez, XY, World->T/15, png(dkbr,1), "/%%/");
```

### 5-3. Far-field output functions

Far-field를 계산하려면 (1) `phaser`를 생성하고, (2) 시뮬레이션이 진행되는 동안 `phaser`를 업데이트한 뒤, (3) 시뮬레이션이 끝나면 `phaser`로부터 far-field를 계산한다.

먼저 `phaser`는 다음 함수로 생성한다. `lambda`는 계산에 사용할 파장이고, 뒤의 여섯 숫자는 phaser box의 범위이다. 범위는 생략할 수 있으며, 생략하면 전체 계산 공간으로 지정된다. 현재 `phaser` 관련 함수는 non-uniform grid를 지원하지 않으므로, phaser box는 uniform grid가 적용되는 영역 안에 지정해야 한다.

```c
phaser Phaser = createPhaser(World, lambda, xmin, xmax, ymin, ymax, zmin, zmax);
```

시뮬레이션이 진행되는 동안에는 다음 함수로 `phaser`를 업데이트한다.

```c
void updatePhaser(World, Phaser);
```

마지막으로, `phaser`로부터 far-field를 계산하는 함수는 다음과 같다.

```c
float complex farField(Phaser, polarization, theta, phi);
float farFieldI(Phaser, polarization, theta, phi);
float farFieldFlux(Phaser, polarization, theta, phi, angle_min, angle_max, dangle);
void farFieldTheta(World, Phaser, phi, filename...);
void farFieldPhi(World, Phaser, theta, filename...);
void farFieldProfile(World, Phaser, map, Nx, Ny, filetype, filename...);
```

`farFieldProfile()`의 `map`에는 다음 값을 쓸 수 있다.

- Far-field maps: `AzimuthalMap`, `NorthernAzimuthalMap`, `SouthernAzimuthalMap`, `CylindericalMap`

## Appendix

### A1. Natural unit system

컴퓨터의 부동소수점 수가 표현할 수 있는 범위에는 한계가 있어서, 계산 결과의 절댓값이 그 한계보다 작아지거나(underflow) 커지면(overflow) 0 또는 무한대가 되어 값을 잃게 된다. 따라서 수치 계산에서는 등장하는 물리량이 모두 1 근처의 값을 갖도록 정규화된 단위계를 쓰는 것이 좋다.

ALiS는 진공 중의 광속($c = 299792458\,\mathrm{m/s}$)과 임피던스($Z_0 = 119.9169832\,\pi\,\Omega$)를 기본 단위로 하는 natural unit system을 사용한다. 따라서 진공의 유전율($\epsilon_0 = Z_0^{-1} c^{-1}$)과 투자율($\mu_0 = Z_0 c^{-1}$)도 모두 1이다. 즉, 속도, 유전율, 투자율, 저항의 단위는 각각 $c$, $\epsilon_0$, $\mu_0$, $Z_0$이다. 그 밖의 물리량은 이 관계를 만족하는 임의의 단위로 나타낼 수 있다.

예를 들어 길이를 $\mathrm{nm}$ 단위로 나타내려면 코드에 길이를 모두 $\mathrm{nm}$ 단위로 적으면 된다. 길이 단위를 $\mathrm{nm}$로 정하면 파수($k$), 시간($t$), 진동수($f$), 각진동수($\omega$)의 단위는 다음과 같다. 즉, 실행 결과로 출력되는 숫자에 다음 값을 곱하면 SI 단위로 나타낸 값이 된다.

| 물리량 | 단위 |
|---|---|
| 길이 ($L$) | $\mathrm{nm}$ |
| 파수 ($k$) | $2\pi\,\mathrm{nm}^{-1} = 6.28\,\mathrm{nm}^{-1}$ |
| 시간 ($t$) | $c^{-1}\,\mathrm{nm} = 3.34\times10^{-18}\,\mathrm{s} = 3.34\,\mathrm{as}$ |
| 진동수 ($f$) | $c\,\mathrm{nm}^{-1} = 3\times10^{17}\,\mathrm{Hz} = 300\,\mathrm{PHz}$ |
| 각진동수 ($\omega$) | $2\pi c\,\mathrm{nm}^{-1} = 1.88\times10^{18}\,\mathrm{s}^{-1} = 1.88\,\mathrm{as}^{-1}$ |

이 단위계에서는 파장($\lambda$)과 주기($T$)가 같은 수치로, 진동수($f$)와 각진동수($\omega$)도 같은 수치로 표시된다는 점을 기억하면 편리하다. 길이 단위를 정해도 전기장($E$), 자기장($H$), 전류($i$), 광도($I$), 일률($P$), 에너지($U$) 등은 유일하게 결정되지 않으므로, 위 관계를 만족하는 단위를 편의에 따라 고르면 된다.

예를 들어 일률의 단위로 $\mu\mathrm{W}$를 쓰면 다른 물리량의 단위는 다음과 같다.

| 물리량 | 단위 |
|---|---|
| 일률 ($P$) | $\mu\mathrm{W}$ |
| 광도 ($I$) | $\mu\mathrm{W/nm^2} = \mathrm{W/\mu m^2}$ |
| 에너지 ($U$) | $c^{-1}\,\mu\mathrm{W}\,\mathrm{nm} = 3.34\times10^{-24}\,\mathrm{J} = 3.34\,\mathrm{yJ}$ |
| 힘 ($F$) | $c^{-1}\,\mu\mathrm{W} = 3.34\times10^{-15}\,\mathrm{N} = 3.34\,\mathrm{fN}$ |
| 전기장 ($E$) | $(Z_0/\Omega)^{1/2}\,\mathrm{mV/nm} = 19.4\,\mathrm{mV/nm}$ |
| 자기장 ($H$) | $(Z_0/\Omega)^{-1/2}\,\mathrm{mA/nm} = 51.5\,\mu\mathrm{A/nm}$ |
| 전류 ($i$) | $(Z_0/\Omega)^{-1/2}\,\mathrm{mA} = 51.5\,\mu\mathrm{A}$ |

일률의 단위로 $\mathrm{W}$를 쓰면 다른 물리량의 단위는 다음과 같다.

| 물리량 | 단위 |
|---|---|
| 일률 ($P$) | $\mathrm{W}$ |
| 광도 ($I$) | $\mathrm{W/nm^2}$ |
| 에너지 ($U$) | $c^{-1}\,\mathrm{W}\,\mathrm{nm} = 3.34\times10^{-18}\,\mathrm{J} = 3.34\,\mathrm{aJ}$ |
| 힘 ($F$) | $c^{-1}\,\mathrm{W} = 3.34\times10^{-9}\,\mathrm{N} = 3.34\,\mathrm{nN}$ |
| 전기장 ($E$) | $(Z_0/\Omega)^{1/2}\,\mathrm{V/nm} = 19.4\,\mathrm{V/nm}$ |
| 자기장 ($H$) | $(Z_0/\Omega)^{-1/2}\,\mathrm{A/nm} = 51.5\,\mathrm{mA/nm}$ |
| 전류 ($i$) | $(Z_0/\Omega)^{-1/2}\,\mathrm{A} = 51.5\,\mathrm{mA}$ |

### A2. Dispersion models

ALiS는 반도체나 금속 같은 dispersive 물질을 위해 conductivity, Drude, Lorentz, critical-points 모델을 지원한다. 한 물질에 최대 6개의 항을 넣을 수 있으며, 복굴절 물질은 $x$, $y$, $z$ 방향별로 2개씩 넣을 수 있다.

$$\varepsilon(\omega) = \varepsilon_\infty + \sum_i \chi_i(\omega)$$

| 모델 | Pole | $\chi_i(\omega)$ |
|---|---|---|
| Conductivity | `{0, σ}` | $\displaystyle -\frac{\sigma_i}{i\omega}$ |
| Drude | `{ω, γ}` | $\displaystyle -\frac{\omega_i^2}{\omega^2 + i\gamma_i\omega}$ |
| Lorentz | `{ω, γ, f}` | $\displaystyle \frac{f_i\,\omega_i^2}{\omega_i^2 - (\omega + i\gamma_i)^2}$ |
| Critical-points | `{ω, γ, f, g}` | $\displaystyle \frac{f_i\,\omega_i^2 - i g_i\,\omega_i\,\omega}{\omega_i^2 - (\omega + i\gamma_i)^2}$ |

### A3. Grid specification

| 배열 원소 | 격자 위치 |
|---|---|
| `E->x[i][j][k]` | $E_x(i-\tfrac12,\ j,\ k)$ |
| `E->y[i][j][k]` | $E_y(i,\ j-\tfrac12,\ k)$ |
| `E->z[i][j][k]` | $E_z(i,\ j,\ k-\tfrac12)$ |
| `H->x[i][j][k]` | $H_x(i,\ j-\tfrac12,\ k-\tfrac12)$ |
| `H->y[i][j][k]` | $H_y(i-\tfrac12,\ j,\ k-\tfrac12)$ |
| `H->z[i][j][k]` | $H_z(i-\tfrac12,\ j-\tfrac12,\ k)$ |

<!-- {% endraw %} -->
