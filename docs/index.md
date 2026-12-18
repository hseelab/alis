---
title: A Light Simulator
---

# ALiS — A Light Simulator

ALiS is a C library for finite-difference time-domain (FDTD) simulations of light.

ALiS는 FDTD (finite-difference time-domain) 광 시뮬레이션을 위한 C 언어 라이브러리입니다.

## Documentation / 문서

- [Reference manual (English)](manual.en.md)
- [레퍼런스 매뉴얼 (한국어)](manual.ko.md)

## Installation / 설치

Install the required packages (Debian/Ubuntu), then clone and build.
필요한 패키지를 설치한 뒤 저장소를 받아 빌드합니다 (Debian/Ubuntu).

```sh
sudo apt install git make gcc libpng-dev libhdf5-dev
git clone https://github.com/hseelab/alis.git
cd alis
make
export PATH=~/alis/bin:$PATH
```

See the [README](https://github.com/hseelab/alis#readme) for details.
자세한 내용은 [README](https://github.com/hseelab/alis#readme)를 참고하세요.

## License / 라이선스

ALiS, including its documentation, is distributed under the
[Artistic License 2.0](https://github.com/hseelab/alis/blob/master/LICENSE).
ALiS와 문서는 Artistic License 2.0에 따라 배포됩니다.
