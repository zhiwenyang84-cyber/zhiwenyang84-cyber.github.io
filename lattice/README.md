# 旋转矩形中的整点 · Lattice points in rotating rectangles

**杨质文 · Zhiwen Yang**　｜　2026-12-28　｜　四篇中英文预印本

[阅读主页与宽五计算器](https://zhiwenyang84-cyber.github.io/lattice/) · [XeLaTeX 全部源码、程序及数据](sources.zip) · [BibTeX](papers.bib)

| 论文 | 中文 PDF | English PDF | XeLaTeX |
|---|---|---|---|
| IV. 长矩形整点计数的一点修正与宽度为五时的精确极值 | [中文](correction-zh.pdf) | [English](correction.pdf) | [中文](correction-zh.tex) · [English](correction.tex) |
| III. 长矩形整点计数中各方向的最优频率 | [中文](directions-zh.pdf) | [English](directions.pdf) | [中文](directions-zh.tex) · [English](directions.tex) |
| II. 长矩形中对角方向何时同时错过整点数的两个极值？ | [中文](diagonal-zh.pdf) | [English](diagonal.pdf) | [中文](diagonal-zh.tex) · [English](diagonal.tex) |
| I. 宽度为一至四的旋转矩形内整点数的极值 | [中文](extrema-zh.pdf) | [English](extrema.pdf) | [中文](extrema-zh.tex) · [English](extrema.tex) |

## 主要结果与范围

- **第四篇**给出任意固定正整数宽度下的一点修正公式，统一充分条件为 n ≥ 2²²(h + 1)¹¹，界较保守。宽度为五时另有覆盖所有整数长度 n ≥ 5 的证明。斜率 1/3 可达到最小值的唯一例外是 n = 7，此时最小值 31、最大值 40。
- **第三篇**先固定宽度，研究哪些方向能在正密度的长度集合上达到精确极值，再求相应宽度的自然密度。对任一指定极值，对角方向反复最优的宽度比例约为 60.4246%。这个比例没有把长度与宽度混合抽样。
- **第二篇**将固定宽度下对角方向同时错过两个极值的长度集合分为三类，允许有限项例外。
- **第一篇**给出宽度 1 至 4 的完整公式。12 × 4 矩形沿对角方向至多含 51 个整点，微调角度后可含 52 个。

第一、二篇首次发布于 2026 年 12 月 27 日。12 月 28 日发布第三、四篇，同时将四篇的中英文稿全部用 XeLaTeX 实际编译。既有文件的公开地址保持不变。[早期札记 v1.1](https://lattice-rectangle-note.xavier-yang.chatgpt.site/) 另存于原址。

## Quick calculation

The files in this directory use UTF-8 and standard Python 3.9+ or Node.js 18+. No package installation is needed for the computations. Run the commands inside this directory. The first argument is length, the second is width.

```sh
python3 count.py 7 5
python3 count.py 100000000000000000000 14
python3 count.py --test
```

[count.py](count.py) uses the formulas in Papers I and IV. For widths above five it reports the sufficient bound for lengths outside its proved range. The test suite compares the formulas against all 252 unrestricted finite runs, compares the general and special formulas in 2,500 large cases and tests alternating Pell corrections at width 14.

## Reproducibility

The standard output of each command below should match the file compared with it. Extra diagnostics are written to standard error. The independent width-five cross-check reads the supplied CSV directly. Run without Python optimization so that assertions remain enabled.

```sh
node verify5.mjs > checked-width5.csv
diff -u width5.csv checked-width5.csv
python3 crosscheck5.py
python3 verify-correction.py > checked-verification.txt
diff -u verification.txt checked-verification.txt
for name in spectrum phases ties
do
  python3 "$name.py" > "checked-$name.csv"
  diff -u "$name.csv" "checked-$name.csv"
done
node verify.mjs > checked-results.csv
diff -u results.csv checked-results.csv
node classes.mjs > checked-frequencies.csv
diff -u frequencies.csv checked-frequencies.csv
node example.mjs > checked-placements.csv
diff -u placements.csv checked-placements.csv
```

- Paper IV uses [two](verify5.mjs) [independent](crosscheck5.py) finite sweeps. Their 26 checks cover 8,177 angular intervals, including the restricted domains. [Endpoint calculations](verify-correction.py) test 23,310 windows and 6,709,986 pairs of nonempty subsets. The four records in [verification.txt](verification.txt) describe explicit improving placements. They do not determine the first length at which the general theorem becomes valid.
- Paper III includes rigorous bounds for [width densities](spectrum.csv) and [ties](ties.csv). [Phase counts](phases.csv) give exact comparisons between fixed directions. The width sample and the limiting integrals serve different purposes.
- Paper II uses [frequencies.csv](frequencies.csv) to compare width classes up to one million.
- Paper I uses [results.csv](results.csv) for 228 unrestricted and 32 restricted runs across 392,190 angular intervals. The computations for widths three and four are part of its proof. [placements.csv](placements.csv) gives the two illustrated 12 × 4 placements.

## Building all eight PDFs

Use TeX Live with XeTeX, ctex, Fandol, amsmath, mathtools, amsthm, booktabs, caption, fancyhdr, needspace and TikZ. All articles are standalone UTF-8 TeX files. Bibliographies and vector illustrations are included in their respective sources.

```sh
mkdir -p build
for name in extrema diagonal directions correction
do
  for suffix in "" "-zh"
  do
    latexmk -xelatex -halt-on-error -outdir=build "$name$suffix.tex"
  done
done
```

## Contributions and status

Zhiwen Yang initiated the project and requested publication. OpenAI language models selected the problems, developed and checked the arguments, drafted the manuscripts and wrote and ran the computations. These are public preprints without independent peer review. The literature check was limited. No claim of priority, journal acceptance, DOI assignment or indexing is made.
