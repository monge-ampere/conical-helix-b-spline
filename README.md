# 圆锥螺旋线的结构化三次 B-spline 逼近

这是一个可直接部署到 GitHub Pages 的中文技术博客，记录圆锥螺旋线三次 B-spline 逼近的解析模型、先验分段、混合重数规划和误差认证方法。作者为冯玮（Wei Feng）。

## 博客内容

- `index.md` 是 GitHub Pages 的博客首页。
- `assets/images/` 保存文章中的图表。
- `_layouts/default.html` 提供页面布局和 MathJax 公式渲染。
- `_config.yml` 保存 Jekyll 配置。
- `conical-helix-b-spline.md` 是不依赖 Jekyll 的独立 Markdown 版本。

PDF 和 LaTeX 文件用于保存和复核技术记录，不影响 GitHub Pages 页面发布。

## 发布到 GitHub Pages

1. 新建一个公开 GitHub 仓库。
2. 将本目录中的文件放到仓库根目录，并提交到 `main` 分支。
3. 打开仓库的 `Settings`，进入 `Pages`。
4. 在 `Build and deployment` 中选择 `Deploy from a branch`，分支选择 `main`，目录选择 `/ (root)`。
5. 如果仓库名称是 `用户名.github.io`，保持 `_config.yml` 中的 `baseurl: ""`。
6. 如果是普通项目仓库，把 `_config.yml` 中的 `baseurl` 改成 `"/仓库名"`，例如 `"/conical-helix-b-spline"`。

页面中的图片和样式使用 `relative_url`，因此两种仓库形式都可以正常部署。

## 本地预览

安装 Jekyll 后，在仓库根目录运行：

```bash
bundle exec jekyll serve
```

然后访问终端显示的本地地址。文章中的公式由 MathJax 在浏览器中渲染。

## 数值复现与 PDF

`reproduction/helix.py` 是独立的 binary64 数值参考程序，`reproduction/make_figures.py` 用于重新生成图表。它们不包含九韶内核的专有代码，只复现解析轨迹、先验分段、固定节点拟合、风险评分、两状态规划和误差诊断。

如果本地安装了 XeLaTeX、Pandoc、SciPy 和 Matplotlib，可以运行：

```bash
python3 reproduction/helix.py
python3 reproduction/make_figures.py
./build_pdf.sh
```

## 证据边界

博客区分独立数值复现、离线高精度检查和实际内核集成结果。文中的混合重数规划仍属于研发方案，正式生产发布还需要对实际内核求值器建立可靠的浮点误差包围，并完成同条件的端到端复核。
