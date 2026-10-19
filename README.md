# primer-gen

一套用于 PCR / RT-qPCR / 突变 genotyping / 转基因检测 / Gibson 组装的 Codex 引物设计技能。

`primer-gen` 以 `primer3` 的热力学参数为核心，但不会只依赖 primer3 的分数：每个引物都要回到用户给定的模板序列上做端点断言，并在需要时对本地参考基因组执行全基因组特异性扫描。

## 功能

- RT-qPCR：跨外显子接头、产物长度窗口、cDNA/gDNA 区分。
- 常规与长片段基因组 PCR。
- 输入驱动的突变 genotyping：flanking PCR + Sanger、RFLP、dCAPS、AS-PCR。
- 转基因检测与未知插入位点的 iPCR 策略。
- Gibson assembly：逐臂 Tm/GC 计算同源臂，不强求左右等长。
- GenBank 输出：引物以 `primer_bind` FEATURE 保存。
- figure-gen 风格的 assay 示意图。

## 安装

### 方式 1 · Codex 技能安装器（推荐）

```text
$skill-installer → install from another repo
repo: Echolees/primer-gen
path: skills/primer-gen
```

安装后落在 `$CODEX_HOME/skills/primer-gen`，默认即 `~/.codex/skills/primer-gen`。

### 方式 2 · clone 后复制技能本体

```powershell
git clone https://github.com/Echolees/primer-gen.git
Copy-Item .\primer-gen\skills\primer-gen "$env:USERPROFILE\.codex\skills\primer-gen" -Recurse
```

目标目录名必须保持为 `primer-gen`。

### 方式 3 · 下载 zip

下载仓库后，将 `skills/primer-gen` 整个目录复制到 `~/.codex/skills/primer-gen`。

## 依赖

- Python 3.9+
- 核心：`primer3-py`、`biopython`、`requests`
- 可选作图：`matplotlib`，并需要单独安装 `figure-gen` 技能

安装核心依赖：

```powershell
cd skills/primer-gen
python -m pip install -r requirements.txt
```

也可以让技能自行检查并安装核心依赖：

```powershell
python scripts/bootstrap.py
python scripts/bootstrap.py --install
```

作图功能默认在 `~/.codex/skills/figure-gen/assets` 查找 `figure-gen` 资源；安装位置不同则设置：

```powershell
$env:FIGURE_GEN_DIR = 'C:\path\to\figure-gen\assets'
```

## 目录结构

```text
primer-gen/
├── README.md
├── LICENSE
├── CHANGELOG.md
└── skills/primer-gen/
    ├── SKILL.md
    ├── agents/openai.yaml
    ├── assets/species.json
    ├── references/
    ├── scripts/
    └── requirements.txt
```

`references/` 包含工作流、验证规则、Gibson、GenBank 和数据源说明；`scripts/` 包含引物设计、全基因组验证、GenBank 构建和作图入口。

## 快速开始

进入技能目录：

```powershell
cd skills/primer-gen
```

查看物种与本地基因组缓存状态：

```powershell
python scripts/design_cli.py genomes --list
```

按需下载参考基因组：

```powershell
python scripts/design_cli.py genomes --install dmel,mmus
```

设计跨外显子接头的 RT-qPCR 引物：

```powershell
python scripts/design_cli.py qpcr `
  --genome dm6 --chrom chr2L --strand - `
  --exons <exon1>,<exon2>,<exon3> `
  --junction auto --size 140-160
```

设计基因组 PCR：

```powershell
python scripts/design_cli.py pcr `
  --genome dm6 --chrom chr2L `
  --window <start-end> --size 140-160
```

从权威引物表构建并校验 GenBank 文件：

```powershell
python scripts/genbank.py build --in product.fasta --out product.gb `
  --circular --primers-file primers.tsv
python scripts/genbank.py check --in product.gb --primers-file primers.tsv
```

## 基因组缓存

仓库不包含全基因组文件。参考基因组按需下载，缓存优先级为：

1. `$PRIMER_CACHE`
2. `~/.cache/primer-gen`
3. `./.primer-cache`

## 核心约束

- 引物序列表是权威记录，GenBank 必须由该表构建并反向校验。
- 每条引物都要报告 exact、1-mismatch 和 3' 端 12/15/18-mer 锚定结果。
- 跨接头 qPCR 引物在基因组上必须为 0 exact、0 one-mismatch。
- Gibson 同源臂逐条按 Tm/GC 定长，不强制左右等长。
- 重建序列必须与用户原始序列逐碱基一致，不得静默删除酶切位点残基。
- GenBank 的结构化注释只有 FEATURES；引物是 `primer_bind` feature。

## 范围与限制

- 所有设计均为 in silico，仍需 melt curve、标准曲线、NTC、-RT、gDNA 对照和已知基因型对照等湿实验验证。
- 单一参考基因组不能覆盖所有品系或群体 SNP；设计时必须说明这一限制。
- 不随仓库分发基因组、私有数据或项目输出。

## License

MIT，见 [LICENSE](LICENSE)。