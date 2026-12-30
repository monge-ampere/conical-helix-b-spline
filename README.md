# 圆锥螺旋线的结构化三次 B-spline 逼近

**在线技术文章：**  
[圆锥螺旋线的结构化三次 B-spline 逼近](https://monge-ampere.github.io/conical-helix-b-spline/)

**作者：** 冯玮（Wei Feng）

本文介绍一套面向 CAD 几何内核的圆锥螺旋线三次非有理 B-spline 逼近方法。方法利用圆锥螺旋线的解析结构建立非均匀先验分段，在固定节点上进行自由控制点拟合，并通过节点重数规划生成候选曲线。所有自由拟合候选均需经过独立的同参数连续域误差检查；未获证时回退到具有解析误差依据的全二重 Hermite 基线。

**建议先阅读在线技术文章**，其中包含完整数学推导、算法流程、误差分析、数值实验和工程边界。本仓库同时保留文章源文件及独立数值复现材料。

## 方法概览

算法流程由以下环节组成：

1. **解析建模与导数界**：利用复数表示推导圆锥螺旋线的高阶导数，并建立四阶导数区间上界。
2. **非均匀先验分段**：依据 Hermite 插值误差界生成公共参数网格，并构造全二重 Hermite 基线。
3. **自由控制点拟合**：在固定先验节点上建立三次 B-spline 加权最小二乘问题，约束整体端点位置和一阶导数。
4. **混合节点重数规划**：全单重候选未通过误差检查时，根据逐段风险指标，通过两状态动态规划选择单重/二重内部节点配置，并重新拟合一次。
5. **连续域误差认证与回退**：对最终存储的节点和控制点进行同参数全域误差检查；只有获得通过结论的候选才可接受，否则回退到 Hermite 基线。

这里需要区分候选优化与误差保证：最小二乘目标下降、风险区间被覆盖或控制点数量减少，都不能单独证明最大位置误差满足容差。候选是否接受，以独立误差检查结果为准。

## 仓库结构

```text
.
├── _config.yml
├── _layouts/
│   └── default.html
├── assets/
│   └── images/
├── index.md
├── conical-helix-b-spline.md
├── conical-helix-b-spline.tex
├── paper/
├── reproduction/
│   ├── helix.py
│   └── make_figures.py
├── build_pdf.sh
└── README.md
```

- `index.md`：GitHub Pages 使用的博客首页内容。
- `_layouts/default.html`：页面布局及 MathJax 数学公式渲染。
- `assets/images/`：文章图表。
- `conical-helix-b-spline.md`：独立 Markdown 版本。
- `conical-helix-b-spline.tex`、`paper/`：论文排版及相关材料。
- `reproduction/`：独立数值参考程序和图表生成脚本。
- `build_pdf.sh`：PDF 构建脚本。

## 数值复现

数值参考程序使用 Python，主要用于复现解析轨迹、先验分段、固定节点拟合、风险评分、两状态规划和误差诊断。图表由独立脚本生成。

```bash
python3 reproduction/helix.py
python3 reproduction/make_figures.py
```

构建 PDF 还需要本地安装 XeLaTeX、Pandoc，以及脚本所需的 Python 科学计算依赖（包括 SciPy 和 Matplotlib）：

```bash
./build_pdf.sh
```

普通 binary64 数值程序用于复现算法行为和实验诊断，不等同于可靠浮点误差认证。完整的认证假设、数值证据及其适用范围请以在线技术文章为准。

## 研究与工程边界

- 本仓库提供公开技术文章、排版材料和独立数值参考程序，不包含 AMX 几何内核的专有源代码或内部构建环境。
- 文章分别讨论解析误差界、离线数值检查和实际内核集成，三者不应混为一谈。
- 混合节点重数规划属于候选生成机制；它本身不构成几何误差证明。
- 生产环境中的可靠误差保证，还需要针对实际内核的曲线求值、参数与控制点存储、浮点舍入及三角函数计算建立相应的可靠包围，并完成同条件端到端验证。
- 位置误差认证不自动保证曲线无自交，也不自动保证后续扫掠曲面或实体的拓扑有效性。

## 在线发布

本项目通过 GitHub Pages 发布：

**[https://monge-ampere.github.io/conical-helix-b-spline/](https://monge-ampere.github.io/conical-helix-b-spline/)**

博客源文件位于仓库根目录的 `index.md`。页面部署配置见 `_config.yml`；当前项目仓库使用 `main` 分支根目录作为 GitHub Pages 发布源。
