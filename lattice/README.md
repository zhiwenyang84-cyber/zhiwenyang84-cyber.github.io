# 整点与无理旋转 · Lattice points and irrational rotations

**杨质文 · Zhiwen Yang**　｜　2026-12-28　｜　九篇中英文预印本

[阅读主页与两款计算器](https://zhiwenyang84-cyber.github.io/lattice/) · [XeLaTeX 全部源码、程序及数据](sources.zip) · [BibTeX](papers.bib)

| 论文 | 中文 PDF | English PDF | XeLaTeX |
|---|---|---|---|
| V. 矩形整点极值的一致估计与大正方形的精确计数 | [中文](uniform-zh.pdf) | [English](uniform.pdf) | [中文](uniform-zh.tex) · [English](uniform.tex) |
| VI. 微小转角改变矩形整点数极值的频率 | [中文](frequency-zh.pdf) | [English](frequency.pdf) | [中文](frequency-zh.tex) · [English](frequency.tex) |
| VII. 长矩形整点极值问题中的例外长度 | [中文](realwidth-zh.pdf) | [English](realwidth.pdf) | [中文](realwidth-zh.tex) · [English](realwidth.tex) |
| VIII. 矩形整点计数极差的分布与上尾计数指数的转变 | [中文](range-zh.pdf) | [English](range.pdf) | [中文](range-zh.tex) · [English](range.tex) |
| IX. 一族二次无理旋转游走中固定高度的访问次数 | [中文](pellwalk-zh.pdf) | [English](pellwalk.pdf) | [中文](pellwalk-zh.tex) · [English](pellwalk.tex) |
| IV. 长矩形整点计数的一点修正与宽度为五时的精确极值 | [中文](correction-zh.pdf) | [English](correction.pdf) | [中文](correction-zh.tex) · [English](correction.tex) |
| III. 长矩形整点计数中各方向的最优频率 | [中文](directions-zh.pdf) | [English](directions.pdf) | [中文](directions-zh.tex) · [English](directions.tex) |
| II. 长矩形中对角方向何时同时错过整点数的两个极值？ | [中文](diagonal-zh.pdf) | [English](diagonal.pdf) | [中文](diagonal-zh.tex) · [English](diagonal.tex) |
| I. 宽度为一至四的旋转矩形内整点数的极值 | [中文](extrema-zh.pdf) | [English](extrema.pdf) | [中文](extrema-zh.tex) · [English](extrema.tex) |

## 主要结果与范围

- **V.** 一百万乘一百万的正方形，最多能装进 1,000,000,618,898 个整点。论文给出所有充分大的整数正方形的精确算法，估计长方形的例外数，并证明正方形计数的纪录次数定理。
- **VI.** 固定整数宽度，在哪些宽度下，微调角度能在无穷多个长度上改变极值？最大值和最小值对应的宽度比例分别约为 32.21637% 和 5.57465%。两类共同占约 0.15036%。
- **VII.** 在任意平面格上，长度不超过给定上限的例外区间总长具有对数渐近公式。回到正方格，宽度为 24.19 时，充分大后每五个连续整数长度恰有四个需要修正最小值。
- **VIII.** 固定宽度、先让长度趋于无穷时，极差分布与两条边一起变化时不同。论文给出两种极限分布的上尾公式，并找出近极端情形的计数指数在何处改变。
- **IX.** 从一条每步只增减一的确定性路径出发，计算它在任意给定时刻前到达各高度多少次。文中给出访问次数之比的渐近公式，以及零点计数的周期波动和精确上下极限。

- **第四篇**给出任意固定正整数宽度下的一点修正公式，统一充分条件为 n ≥ 2²²(h + 1)¹¹，界较保守。宽度为五时另有覆盖所有整数长度 n ≥ 5 的证明。斜率 1/3 可达到最小值的唯一例外是 n = 7，此时最小值 31、最大值 40。
- **第三篇**先固定宽度，研究哪些方向能在正密度的长度集合上达到精确极值，再求相应宽度的自然密度。对任一指定极值，对角方向反复最优的宽度比例约为 60.4246%。这个比例没有把长度与宽度混合抽样。
- **第二篇**将固定宽度下对角方向同时错过两个极值的长度集合分为三类，允许有限项例外。
- **第一篇**给出宽度 1 至 4 的完整公式。12 × 4 矩形沿对角方向至多含 51 个整点，微调角度后可含 52 个。

第一、二篇首次发布于 2026 年 12 月 27 日。其余各篇于 12 月 28 日发布。各篇的中英文稿均已用 XeLaTeX 编译。既有文件的公开地址保持不变。[早期札记 v1.1](https://lattice-rectangle-note.xavier-yang.chatgpt.site/) 另存于原址。

## Reproducing Papers V–IX

All verification programs in this directory use Python 3.9+ or Node.js 18+ and the standard library. Extract [the complete source archive](sources.zip) to an empty directory and run the commands there. Leave Python assertions enabled. Each comparison should report equal files. The square sweep may take several minutes.

```sh
python3 uniform.py 1000000
python3 uniform.py 1000000000000 100000000001
node square-sweep.mjs > checked-squares.csv
diff -u squares.csv checked-squares.csv
python3 uniform.py --table > checked-uniform.csv
diff -u uniform.csv checked-uniform.csv
for name in records obstructions tilt dual range-law range-pairs pellwalk walk-check
do
  python3 "$name.py" > "checked-$name.csv"
  diff -u "$name.csv" "checked-$name.csv"
done
python3 realwidth.py > checked-realwidth.txt
diff -u realwidth.txt checked-realwidth.txt
```

- **V.** [uniform.py](uniform.py) distinguishes certified extrema from finite-direction candidates when the sufficient bound fails. The [online calculator](https://zhiwenyang84-cyber.github.io/lattice/#square) uses exact enumeration for sides 1 to 64. For other sizes it omits unresolved values and uses a search radius of at most 32. [records.csv](records.csv) labels diagonal-only rows. [obstructions.csv](obstructions.csv) gives strict improvements over a restricted direction search.
- **VI.** [tilt.csv](tilt.csv) encloses the width densities by integrating the exact test over gain intervals. [dual.csv](dual.csv) lists 1,507 qualifying widths among the first million. At such widths the two types of corrections occur at different sufficiently large lengths.
- **VII.** [realwidth.txt](realwidth.txt) verifies period-five examples and explicit placements with rational widths. The placements give attainable bounds. They do not establish a first threshold for the eventual formulas.
- **VIII.** [range-law.csv](range-law.csv) separates limiting values and finite width samples. [range-pairs.csv](range-pairs.csv) counts pairs in the leading model P of equation (14), with a floating-point comparison against the limiting probability. It does not enumerate the exact extrema of every finite rectangle.
- **IX.** [pellwalk.csv](pellwalk.csv) checks the visit profiles, record indices and zero digits by direct iteration through a million times each for b = 1, 2, 3 and 5. The related record and zero classifications of Bruin and Fokkink are credited in the article. A second [integer verification](walk-check.py) checks the zero count at 480,000 cutoffs and the walk identities on 3,000,000 terms.


## Earlier papers

The files in this directory use UTF-8 and standard Python 3.9+ or Node.js 18+. No package installation is needed for the computations. Run the commands inside this directory. For count.py the first argument is length and the second is width.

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

## Building the bilingual PDFs

Use TeX Live with XeTeX, ctex, Fandol, amsmath, mathtools, amsthm, booktabs, caption, fancyhdr, needspace and TikZ. All articles are standalone UTF-8 TeX files. Bibliographies and vector illustrations are included in their respective sources.

```sh
mkdir -p build
for name in extrema diagonal directions correction uniform frequency realwidth range pellwalk
do
  for suffix in "" "-zh"
  do
    latexmk -xelatex -halt-on-error -outdir=build "$name$suffix.tex"
  done
done
```

## Contributions and status

Zhiwen Yang initiated the project and requested publication. OpenAI language models selected the problems, developed and checked the arguments, drafted the manuscripts and wrote and ran the computations. These are public preprints without independent peer review. The literature check was limited. No claim of priority, journal acceptance, DOI assignment or indexing is made.
