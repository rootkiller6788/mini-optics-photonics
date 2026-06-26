# Mini Optics & Photonics（迷你光学与光子学）

一套**从零开始、零外部依赖的 C 语言实现**，覆盖大学级光学与光子学理论。每个模块对标 MIT、Stanford 等顶尖高校课程，将教材公式转化为可运行的 C 代码，架通理论与实践的桥梁。

## 子模块

| 子模块 | 主题 | 对标课程 |
|------|------|----------|
| [mini-fiber-optics](mini-fiber-optics/) | 光纤波导、数值孔径、V 参数、衰减（瑞利散射 / 红外吸收）、模间色散、光纤布拉格光栅、EDFA 放大器、非线性 Kerr / SPM / XPM 效应、脉冲传播 | MIT 8.07, Stanford EE247 |
| [mini-geometrical-optics](mini-geometrical-optics/) | 光线光学（Snell / Fresnel / TIR / Brewster）、薄透镜方程、透镜制造公式、ABCD 光线传输矩阵、近轴光线追迹、孔径 / 光阑分析、Seidel 像差 | MIT 8.07, Hecht |
| [mini-laser-physics](mini-laser-physics/) | Einstein A/B 系数、粒子数反转、三能级 & 四能级速率方程、Schawlow-Townes 阈值条件、光学谐振腔（稳定 / 临界 / 非稳）、高斯 TEM₀₀ 光束、ABCD 光束传播、Maxwell-Bloch 半经典动力学 | MIT 8.07, Stanford PHYSICS 430 |
| [mini-nanophotonics](mini-nanophotonics/) | 表面等离激元（SPP）、Mie 散射（核壳 / Rayleigh）、一维 / 二维光子晶体能带结构、腔量子电动力学（Purcell 因子、Jaynes-Cummings、强耦合）、超材料（Maxwell-Garnett、NRW 参数反演）、FDTD（2D TMz）、近场光学、传输矩阵多层膜 | MIT 8.07, Stanford EE236A, Berkeley EE290F |
| [mini-nonlinear-optics](mini-nonlinear-optics/) | χ⁽²⁾ 过程（SHG、SFG、DFG、OPO）、相位匹配（双折射 / 准相位匹配）、χ⁽³⁾ 效应（自相位调制、交叉相位调制、四波混频）、非线性薛定谔方程（NLSE）、Raman / Brillouin 散射、非线性晶体材料 | MIT 8.07, Stanford EE236C |
| [mini-optical-instrument](mini-optical-instrument/) | 光程、Fermat 原理、干涉测量（Fabry-Perot、Michelson、Mach-Zehnder、Sagnac）、偏振测量（Jones / Mueller / Stokes）、光谱学（光栅 / 棱镜 / 傅里叶变换）、薄膜增透 / 高反涂层、辐射度学 / 光度学 | MIT 8.07, Stanford PHYSICS 230 |
| [mini-quantum-optics](mini-quantum-optics/) | Fock（数）态、相干态、压缩态、密度矩阵形式、Wigner 准概率函数、Jaynes-Cummings 模型、光子统计（g⁽²⁾、Mandel Q）、腔 QED、分束器变换、量子 Langevin 方程 | MIT 8.422, Stanford AP387 |
| [mini-wave-optics](mini-wave-optics/) | 标量波动方程、平面 / 球面 / 高斯 / 倏逝波、叠加与干涉（Young、牛顿环、多光束）、Fraunhofer 与 Fresnel 衍射（单缝、圆孔、光栅）、偏振（Jones 2×1、Stokes 4-矢量、Mueller 4×4、Poincaré 球）、时间 & 空间相干性、傅里叶光学（2D FFT 传播、4f 系统） | MIT 8.07, Stanford EE236A |

## 设计理念

- **零外部依赖** — 纯 C（C99/C11），仅依赖 `libc` 和 `libm`
- **模块独立** — 每个目录自带 `Makefile`、`include/`、`src/`、`examples/`、`demos/`、`tests/`
- **理论到代码的映射** — 每个模块包含 `docs/`，提供课程对标说明与教材参考
- **可动手运行的演示** — 光纤链路模拟器、光线追迹器、激光腔设计器、SPP 色散绘图、干涉图生成器、量子态演化、衍射图样计算器等

## 构建方式

每个模块独立构建。进入任意模块目录并运行：

```bash
cd mini-fiber-optics
make all    # 构建全部
make test   # 运行测试
```

需要 **GCC** 和 **GNU Make**。

## 项目结构

```
mini-optics-photonics/
├── mini-fiber-optics/          # 光纤波导与光通信
├── mini-geometrical-optics/    # 几何光学、透镜与透镜系统
├── mini-laser-physics/         # 激光增益介质、谐振腔与动力学
├── mini-nanophotonics/         # 等离激元、光子晶体与超材料
├── mini-nonlinear-optics/      # χ⁽²⁾ 与 χ⁽³⁾ 非线性光学过程
├── mini-optical-instrument/    # 干涉测量、光谱学与偏振测量
├── mini-quantum-optics/        # 光量子态与腔量子电动力学
└── mini-wave-optics/           # 干涉、衍射、偏振与相干性

```

## 许可证

MIT
