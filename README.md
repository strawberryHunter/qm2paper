# QM2Paper

Give it a folder of quantum chemistry outputs and get a paper back: energy profile, structures, IR spectrum, tables, a methods section with its references, and the supporting information. A CSV or Excel file will do as well, such as a PMF along a collective variable. Every number shows the file and line it was read from.

![QM2Paper in the browser](docs/window.png)

[This paper](examples/diels-alder_paper/paper.pdf) was made from four output files. [The example below](#an-example-from-outputs-to-pdf) shows how.

It reads **Gaussian** (98 to 16), **ORCA** (2.6 to 6.1), **NWChem** (6 and 7), **Psi4** (1.0 and newer), **QUICK** and **xTB** (6) and writes **PDF, Word and HTML**, the figures as SVG and PNG, the numbers as CSV, the structures as XYZ, and its own input as JSON. It is a single file that needs Python 3.8 or newer and nothing else. Your files stay on your computer.

[한국어](#한국어)

## Install

Download [`qm2paper.py`](qm2paper.py) and run it with `python3 qm2paper.py` (`py qm2paper.py` on Windows), or install the command:

```bash
pip install https://github.com/strawberryHunter/qm2paper/archive/refs/heads/main.zip
```

The PDF and the PNG figures are drawn by Chrome, Edge or Chromium. Without one of them everything else is still written, and `paper.html` can be printed to a PDF from any browser (Safari prints one column instead of two).

## An example from outputs to PDF

[`examples/diels-alder`](examples/diels-alder) holds the outputs of four NWChem jobs: butadiene, ethylene, the transition state and cyclohexene. [Download the repository](https://github.com/strawberryHunter/qm2paper/archive/refs/heads/main.zip), unpack it, open a terminal in its folder and run

```bash
python3 qm2paper.py examples/diels-alder
```

It prints what it read and what you should look at:

```text
diels-alder: three states, ΔG in kcal/mol at B3LYP-D3(BJ)/6-31G(d), 298.15 K
  butadiene + ethylene      0.00
  TS                       29.96
  cyclohexene             -29.85

To check
  - The names do not say which side is the reactant. butadiene + ethylene was taken because it is higher in energy.
  - The number of molecules changes along the reaction. Gibbs energies refer to 1 atm.

Written to diels-alder_paper: paper.docx, paper.html, paper.json, paper.pdf, figures, numbers.csv, structures.xyz
```

This is the first page of `paper.pdf`. The second one is the supporting information, with the file and line of every energy.

<img src="docs/example.png" width="600" alt="First page of the paper made from the four outputs">

Both examples can be looked at here without running anything:

| Input | Command | Result |
|---|---|---|
| [four NWChem outputs](examples/diels-alder) | `python3 qm2paper.py examples/diels-alder` | [PDF](examples/diels-alder_paper/paper.pdf), [all files](examples/diels-alder_paper) |
| [four CSV files](examples/tables) with made-up numbers | `python3 qm2paper.py examples/tables` | [PDF](examples/tables_paper/paper.pdf), [all files](examples/tables_paper) |

For your own calculation, put its outputs in a folder and give the name of that folder instead.

### Put your PDF on GitHub

1. On GitHub, open your repository, or make one with **New repository**.
2. Choose **Add file**, then **Upload files**, and drag the result folder, such as `my_reaction_paper`, onto the page.
3. Press **Commit changes**. GitHub shows `paper.pdf` in the browser when you click on it.
4. To link to it from your README, write `[Paper](my_reaction_paper/paper.pdf)`.

In a public repository everyone can read these files. They contain the names of your output files, the energies and the coordinates, so use a private one for unpublished work.

## Use

### In the browser

```bash
qm2paper
```

Drop a folder or files on the page, or paste cells from a spreadsheet. At the left you can rename, reorder and leave out states, and choose the energy, the unit, the zero of the scale, the level of theory and, if your frequency jobs offer more than one, the temperature. **Text** opens fields for the abstract, introduction, methods, discussion, conclusion and acknowledgments. The paper follows at the right. Point at a number to see where it comes from.

On a remote machine, `qm2paper` prints the `ssh` command that brings the page to your own computer.

### On the command line

```bash
qm2paper examples/diels-alder
qm2paper my_reaction --energy G --unit kJ/mol --title "My title" -o my_paper
```

The files go to `diels-alder_paper` and `my_paper`. `qm2paper --help` lists all options.

### From a table

```bash
qm2paper pmf.csv
qm2paper examples/tables
qm2paper run.xlsx -x "Time (ns)" -y "RMSD (Å)"
```

![A paper from four CSV files](docs/tables.png)

This page was made from the four files in [`examples/tables`](examples/tables). What is drawn follows from the columns:

| In the table | In the paper |
|---|---|
| states and their energies | energy profile, or a comparison of conformers and isomers, as from outputs |
| numbers along a coordinate, such as a PMF along a CV or an RMSD over time | curves; for a PMF also its maxima and minima. Several columns share a figure, and so do files with the same columns |
| a value over two coordinates, such as a PMF over two CVs | map; for energies also the minima and the lowest passes between them |
| numbers against numbers in no order | points |
| calculated next to measured values | points around the line of equal values, with the mean deviation and the correlation |
| names with values, such as k<sub>cat</sub> by variant | values with their errors, in a figure and a table |

Units come from the headings: `PMF (kcal/mol)`, `PMF / kcal/mol` and `pmf_kcal_mol` are the same. A column called `error`, `SD`, `SE` or `±` belongs to the one before it, and `12.3 ± 0.4` in one cell is fine too. Files of PLUMED, WHAM and GROMACS (`.xvg`) can be used as they are. A file may hold several tables below each other: each gets a figure, and the same curve for two systems shares one. If you want something else, choose it in the browser, with `-x`, `-y` and `--plot`, or in a JSON file.

Methods and references cannot be read from a table, so that part is yours to write.

### With a JSON file

For names, order and text of your own:

```json
{
  "title": "Diels–Alder reaction of butadiene and ethylene",
  "authors": "A. Author, B. Author",
  "folder": "diels-alder",
  "energy": "G",
  "states": [
    {"label": "butadiene", "files": "butadiene.out.gz"},
    {"label": "ethylene", "files": "ethylene.out.gz"},
    {"label": "Reactants", "sum": ["butadiene", "ethylene"]},
    {"label": "TS", "files": "TS.out.gz"},
    {"label": "Cyclohexene", "files": "cyclohexene.out.gz"}
  ]
}
```

```bash
qm2paper examples/diels-alder.json
cat examples/diels-alder.json | qm2paper -
```

Numbers without any output files work as well:

```json
{"energy": "G", "unit": "kcal/mol", "states": {"R": 0, "TS1": 17.4, "IM": 5.2, "TS2": 12.8, "P": -6.1}}
```

Figures from tables, next to the outputs of a folder or alone:

```json
{
  "title": "Free energy along the proton transfer",
  "methods": "Umbrella sampling with 41 windows was used.",
  "tables": [
    {"name": "Wild type and mutant", "file": {"Wild type": "wt.csv", "K45A": "k45a.csv"}, "axis": "PMF"},
    {"name": "Free energy surface", "file": "fes.dat", "plot": "map", "x": ["d1", "d2"], "y": {"Free energy (kJ/mol)": "file.free"}},
    {"name": "Rates", "columns": {"Variant": ["WT", "K45A"], "kcat (s-1)": [12.3, 0.4], "error": [0.8, 0.1]}}
  ]
}
```

Every result folder holds a `paper.json` with all names and choices filled in. Edit it and run `qm2paper` on it to get the changed paper. Files in that folder that you changed yourself, such as `paper.docx`, are never overwritten: the new ones are written next to them as `paper-2.docx`.

### From Python

```python
import qm2paper

p = qm2paper.run("examples/diels-alder", unit="kJ/mol")      # or a JSON file, or a dict with the same keys

for s in p.sets[0].states:
    print(s.label, round(s.dE, 1))
    for file, line, text in s.dE.sources:
        print("   ", file, line, text)
print(p.outputs.get("pdf"))
```

## JSON keys

All keys are optional. A folder, files or numbers are enough.

| Key | Value |
|---|---|
| `folder`, `files` | where the outputs are, relative to the JSON file; `files` takes names, folders or patterns such as `"ts*/*.log"`, and `"a.log#2"` for the second job in a file |
| `states` | list of states in the order they should appear, see below |
| `sets` | several figures and tables in one paper: a list of `{"name": …, "states": …}`, each with its own `type`, `energy`, `unit` and so on |
| `type` | `reaction`, `conformers`, `isomers` or `molecules` |
| `energy` | `G`, `H`, `E0` (E + ZPE) or `E` |
| `unit` | `kcal/mol`, `kJ/mol`, `eV` or `meV` |
| `numbers_in` | unit of the numbers you typed in, `hartree` included. Without it, energies that are all negative and have more than three decimals are total energies in hartree, and all others are relative energies in `unit` |
| `level` | level of theory of the electronic energies, such as `"M06-2X/def2-TZVP"`; `"M06-2X/def2-TZVP//B3LYP/6-31G(d)"` names that of the structures too |
| `reference` | the state that is set to zero |
| `temperature` | in K, for populations, and to choose between frequency jobs at several temperatures |
| `quasi_harmonic` | `true` for quasi-harmonic entropies |
| `standard_state` | `1 atm`, which leaves the pressure as it is in the frequency jobs, or `1 M` |
| `exclude` | files to leave out |
| `tables` | figures from tables, see below |
| `title`, `authors`, `affiliation`, `abstract`, `introduction`, `methods`, `discussion`, `conclusion`, `acknowledgments` | your own text; title and abstract are written for you if they are missing |
| `output`, `formats` | where to write, and which of `pdf`, `docx`, `html`, `csv`, `xyz`, `svg`, `png` |

A state is an object with a `label` and one of these:

| Key | Value |
|---|---|
| `files` | the outputs of this state |
| `G`, `H`, `E0`, `E` | a number, total or relative (see `numbers_in`), or one with a unit of its own such as `"72.8 kJ/mol"` |
| `dG`, `dH`, `dE0`, `dE` | a relative number |
| `sum` | labels of states that are added up, such as separate reactants |

A number next to `files` takes the place of the one in the files. `"degeneracy": 2` counts a conformer twice, and `"ts": true` marks a transition state whose name does not say so. Keys that begin with `//` are notes for yourself and are kept in `paper.json`.

A table is an object with a `file` or `columns` and, if you want something else than what is drawn by itself, these:

| Key | Value |
|---|---|
| `file` | a CSV or Excel file, or `pmf.txt#20` for the table in it that line 20 belongs to. Several share a figure: `["wt.csv", "k45a.csv"]`, or with names `{"WT": "wt.csv", "K45A": "k45a.csv"}` |
| `columns` | the numbers themselves: `{"CV (Å)": [1, 2, 3], "PMF (kcal/mol)": [0, 18, -2]}`. From Python these may be arrays |
| `plot` | `line`, `points`, `map`, `bars` (a row for every name) or `none` (the table alone) |
| `x`, `y`, `error` | columns by their heading or number. `y` and `error` may be lists, `x` is a list of two for a map. `{"ξ (Å)": "CV"}` gives a column another name |
| `name`, `axis` | what the figure and its vertical axis are called |

`plot`, `x`, `y`, `error` and `axis` also work at the top of the file, for all tables.

## How the files are read

- Jobs on the same geometry belong to one state, whatever the files are called. The name comes from the file or its folder: `TS1/opt.log`, `TS1_freq.log`. One file may hold several jobs or structures (`--Link1--`, `$new_job`, several tasks).
- Structures with the same atoms and charge in one folder share a figure and a table. With a transition state, or with names such as R and P, they make a reaction, otherwise a set of conformers or isomers.
- The order along a reaction comes from names such as R, TS1, IM1 and P, or from numbers in front of the names (`1_cis`, `2_ts`, `3_trans`). `TS1_r` and `TS1_f` are the two ends of a reaction path. `endo-TS` and `exo-TS`, or `TS1a` and `TS1b`, become two pathways in one figure. If no name says which side is the reactant, the paper tells you which one was taken.
- Separate molecules are added up when that gives the atoms of the other states. Of several conformers of such a molecule the most stable one counts.
- The electronic energy is taken at the best level that all states of the figure have. Zero-point and thermal corrections come from the frequency jobs, so a structure without one is not in a figure of Gibbs energies. A pair of single points with and without solvent gives the solvation energy.
- Structures that were optimised at several levels are not mixed: one level is used, and the paper names the others so that you can ask for them with `level`.
- Of frequency jobs at several temperatures, those at the temperature that most structures have are used, and at a tie those nearest to 298.15 K.
- Conformers that ended in the same minimum are counted once.
- Unfinished jobs, scans, reaction paths, excited states and files that do not fit are left out. The paper lists each of them with the reason.
- In a folder with outputs, tables wait until you ask for them with `tables` or add them in the browser. Of an Excel file the first sheet with numbers is read.
- **To check** names what a referee would ask about: imaginary modes, spin contamination, mixed versions, missing dispersion, soft modes.

Read the paper before you send it on. The methods text says what the outputs say, and cannot know why you chose a method.

## Tests

```bash
python3 -m unittest discover -s tests
```

## License

MIT. The files in `tests/data` come from cclib and QUICK and keep their own licenses, see [tests/data/README.md](tests/data/README.md).

## 한국어

양자화학 계산 결과 폴더를 넣으면 에너지 그래프, 구조 그림, 표, 계산 방법, 참고문헌이 들어간 논문(PDF, Word)이 나옵니다. 모든 숫자에 원본 파일과 줄 번호가 붙습니다.

쓰려는 컴퓨터의 터미널에서 먼저 설치합니다. Windows, Mac, Linux 모두 같습니다.

```bash
pip install https://github.com/strawberryHunter/qm2paper/archive/refs/heads/main.zip
```

| 터미널에 치는 것 | 하는 일 |
|---|---|
| `qm2paper` | 브라우저 화면이 열립니다. 폴더나 파일을 끌어다 놓고, 왼쪽 **Text**에서 초록부터 결론까지 직접 씁니다. |
| `qm2paper 내_계산_폴더` | 화면 없이 바로 만듭니다. |
| `qm2paper pmf.csv` | CSV나 엑셀 파일도 됩니다. CV에 따른 PMF, 실험값 표 등 |
| `qm2paper input.json` | 이름, 순서, 제목을 JSON으로 정합니다. |

### 예제: 계산 파일에서 PDF까지

[`examples/diels-alder`](examples/diels-alder)에 NWChem 계산 파일 네 개(butadiene, ethylene, 전이 상태, cyclohexene)가 있습니다. [저장소를 내려받아](https://github.com/strawberryHunter/qm2paper/archive/refs/heads/main.zip) 압축을 풀고, 그 폴더에서 터미널을 열어 실행합니다.

```bash
python3 qm2paper.py examples/diels-alder
```

`diels-alder_paper` 폴더가 생기고 그 안에 [`paper.pdf`](examples/diels-alder_paper/paper.pdf), Word 파일, 그림이 들어갑니다. 연습용으로 지어낸 숫자가 든 [CSV 네 개로 만든 PDF](examples/tables_paper/paper.pdf)도 있습니다. 내 계산은 폴더 이름만 바꿔 넣으면 됩니다.

만든 PDF를 GitHub에 올리는 방법:

1. GitHub에서 내 저장소를 엽니다. 없으면 **New repository**로 만듭니다.
2. **Add file**, **Upload files**를 차례로 누르고 결과 폴더를 끌어다 놓습니다.
3. **Commit changes**를 누릅니다. `paper.pdf`를 누르면 브라우저에서 바로 보입니다.
4. README에 `[논문](my_reaction_paper/paper.pdf)`처럼 적으면 링크가 됩니다.

공개 저장소에 올린 파일은 누구나 볼 수 있습니다. 에너지와 좌표, 계산 파일 이름이 들어 있으니 발표 전 자료는 비공개 저장소에 올리세요.

### 그 밖에

설치하지 않고 [`qm2paper.py`](qm2paper.py)만 받아 `python3 qm2paper.py`(Windows는 `py qm2paper.py`)로 실행해도 똑같습니다.

- CSV와 엑셀: CV 하나에 따른 PMF는 곡선으로, CV 두 개에 따른 PMF는 색 지도로 그리고 최소점과 그 사이의 가장 낮은 고개를 찾습니다. 변이체별 값 같은 표는 오차와 함께 그립니다. 엑셀에서 복사한 칸을 브라우저 화면에 바로 붙여넣어도 됩니다. 예시는 [examples/tables](examples/tables)에 있습니다.
- Python 3.8 이상이 있어야 합니다. PDF와 PNG 그림은 Chrome, Edge, Chromium 중 하나가 있을 때 나옵니다. 없으면 나머지만 만들어지고, `paper.html`을 브라우저에서 인쇄하면 PDF가 됩니다.
- 계산 파일 없이 숫자만 있어도 됩니다: `{"energy": "G", "states": {"R": 0, "TS": 17.4, "P": -6.1}}`
- 결과 폴더의 `paper.json`을 고쳐서 다시 실행하면 고친 논문이 나옵니다. 직접 고친 파일은 덮어쓰지 않습니다.
- 쓰지 않은 파일은 이유와 함께 논문 끝에 적힙니다.
