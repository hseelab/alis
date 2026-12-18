# ALiS — A Light Simulator

ALiS is a C library for finite-difference time-domain (FDTD) simulations of light.

ALiS는 FDTD (finite-difference time-domain) 광 시뮬레이션을 위한 C 언어 라이브러리입니다.

## Installation / 설치

Install the required packages (Debian/Ubuntu).
필요한 패키지를 설치합니다 (Debian/Ubuntu).

```sh
sudo apt install git make gcc libpng-dev libhdf5-dev
```

Clone the repository into your home directory and build.
홈 디렉터리에 저장소를 받아 빌드합니다.

```sh
git clone https://github.com/hseelab/alis.git
cd alis
make
```

Add the `bin` directory to `PATH` in `~/.bashrc`.
`~/.bashrc`에 `bin` 디렉터리를 `PATH`로 추가합니다.

```sh
export PATH=~/alis/bin:$PATH
```

Run an example to check the installation.
예제를 실행하여 설치를 확인합니다.

```sh
source ~/.bashrc
cd ~/alis/examples
alis Dipole_PML
```

On NFSv3, add the following to `~/.bashrc` to write `*.h5` files (not needed on NFSv4).
NFSv3 환경에서 `*.h5` 파일을 저장하려면 `~/.bashrc`에 다음을 추가합니다 (NFSv4에서는 불필요).

```sh
export HDF5_USE_FILE_LOCKING=FALSE
```

## Documentation / 문서

- Reference manual (English): [docs/manual.en.md](docs/manual.en.md)
- 레퍼런스 매뉴얼 (한국어): [docs/manual.ko.md](docs/manual.ko.md)
- Dielectric function fitting / 유전함수 피팅: [tools/dffit.ipynb](tools/dffit.ipynb)

## License / 라이선스

ALiS, including its documentation, is distributed under the Artistic License 2.0.
ALiS와 문서는 Artistic License 2.0에 따라 배포됩니다.
See / 전문: [LICENSE](LICENSE)
