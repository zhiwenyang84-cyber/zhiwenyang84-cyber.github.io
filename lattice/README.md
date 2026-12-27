# 旋转矩形中的整点 · Lattice points in rotating rectangles

**杨质文 · Zhiwen Yang**　｜　2026-12-27　｜　两篇公开预印本

[在线阅读与 12 × 4 几何示例](https://zhiwenyang84-cyber.github.io/lattice/) · [全部源码和数据](sources.zip) · [BibTeX](papers.bib)

| 论文 | 中文 | English | XeLaTeX |
|---|---|---|---|
| I. 宽度为一至四的旋转矩形内整点数的极值 | [中文 PDF](extrema-zh.pdf) | [English PDF](extrema.pdf) | [中文](extrema-zh.tex) · [English](extrema.tex) |
| II. 长矩形中对角方向何时同时错过整点数的两个极值？ | [中文 PDF](diagonal-zh.pdf) | [English PDF](diagonal.pdf) | [中文](diagonal-zh.tex) · [English](diagonal.tex) |

第一篇给出宽度 1、2、3、4 的完整极值公式。宽度为 4 时，12 × 4 矩形在斜率 1 下最多包含 51 个整点，改为斜率 33/35 后可包含 52 个。第二篇给出四项比较判据，用以区分固定宽度下对角方向同时错过两个极值的三类长度集合，并计算三类宽度的自然密度。定理 1 的长度结论允许有限个例外。它没有给出每个宽度从何时起稳定的有效界。

中英文 PDF、HTML 网页和 TeX 源文件来自同一份分语种文稿。网页用浏览器原生 MathML 显示公式。发布的 PDF 采用独立排版程序生成。在本次环境中无法运行 XeLaTeX，所附 TeX 源码未经过编译检验。中文 PDF 使用标准简体中文字体映射。阅读器若缺少相应的中文字形，可直接阅读网页或编译中文源文件。

## Reproduction

The three scripts use standard JavaScript with integer checks and have no package dependencies. Run them with a current Node.js release from this directory. The enumeration takes longer than the other two checks. The first ten examples of each width class are also sent to standard error.

```sh
node verify.mjs > reproduced-results.csv
diff -u results.csv reproduced-results.csv
node classes.mjs > reproduced-frequencies.csv
diff -u frequencies.csv reproduced-frequencies.csv
node example.mjs > reproduced-placements.csv
diff -u placements.csv reproduced-placements.csv
```

- [verify.mjs](verify.mjs) enumerates translations in every open slope interval for 228 unrestricted and 32 restricted runs. The 392,190 intervals in [results.csv](results.csv) include repeated domains for the restricted runs. The checks at widths three and four form a finite part of the proof in Paper I. The other two widths have separate analytic proofs.
- [classes.mjs](classes.mjs) applies the arithmetic test of Paper II to widths 1 through 1,000,000. [frequencies.csv](frequencies.csv) counts 622 cofinite cases, 19,014 Pell cases and 980,364 finite cases. These are empirical counts of widths. They do not establish a length threshold or prove a limiting density.
- [example.mjs](example.mjs) independently tests all candidate lattice sites of the two illustrated rectangles by strict integer inequalities. [placements.csv](placements.csv) gives the original coordinates and the scaled coordinates X = x + y, Y = x − y. The center and scale of each rectangle are specified in the script.

## Typesetting

Use a recent TeX Live distribution including XeLaTeX, ctex, Fandol, amsmath, amsthm, booktabs, caption and fancyhdr. Compile in a new directory to preserve the supplied PDFs.

```sh
mkdir -p build
for paper in extrema extrema-zh diagonal diagonal-zh
do
  xelatex -halt-on-error -output-directory=build "$paper.tex"
  xelatex -halt-on-error -output-directory=build "$paper.tex"
done
```

The PDFs were generated directly by a separate mathematical typesetter. The matching TeX sources were checked structurally but have not been compiled here. Their pagination may differ. The HTML versions use native MathML and can be opened locally with paper.css.

## Contributions and status

Zhiwen Yang initiated the project and requested public release. An OpenAI language model selected the questions, developed the arguments, wrote the manuscripts and programs, and executed the calculations in a JavaScript runtime. Neither preprint has undergone independent peer review. The literature check was limited. No priority, journal acceptance, DOI assignment or indexing is claimed.

The two manuscripts expand the [earlier online note, version 1.1](https://lattice-rectangle-note.xavier-yang.chatgpt.site/). The original remains available at its existing address.
