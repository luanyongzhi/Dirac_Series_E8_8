# Dirac series of the split real group E₈(8)

[GitHub repository](https://github.com/luanyongzhi/Dirac_Series_E8_8)

Computational supplement to *Dirac series of the split real group E8(8)*.
The classification consists of **279 fully supported representations** and
**6,009 strings**. The strings describe infinitely many representations.
Their **40,039** admissible zero patterns count regions, not individual modules.

## Find a representation

Start with [series6288.csv](series6288.csv). Its first 279 records are single
parameters. The other records give the interior parameter and the allowed
boundary values of a string. [FS279.csv](FS279.csv) identifies each single
parameter and its nonvanishing witness. [walls914.csv](walls914.csv) lists
the minimal forbidden sets of exterior zeros.

Read [TABLES.md](TABLES.md) before interpreting the parameters. In particular,
nodes start at zero, the column `twice_nu` contains 2ν, and the component
code is essential. For example, in `x176c0` either node 5 or node 7 may
vanish separately. Their simultaneous vanishing is forbidden.

## Reproduce the tables offline

Use a 64-bit installation of Python 3.10 or later with its standard library.
Run commands in the repository root. Keep assertions enabled. Do not set
`PYTHONOPTIMIZE` or pass `-O`. On Windows use `python` in place of `python3`.

```sh
python3 -B reproduce.py --check-only
python3 -B reproduce.py --out ../rebuilt
```

The first command verifies SHA-256 digests. The second verifies the digests
again, replays the finite decisions and compares all three tables byte for
byte. Use a new output directory. Omit `--out ../rebuilt` to check the tables
without writing files. A successful run ends with

```text
PASS 279 fully supported members, 6009 strings, 40039 positive proper regions
```

The replay uses the recorded Atlas data and finite witnesses under
`evidence/`. It checks the parameter joins, certificate arithmetic and
boundary tests. It also prints the regional counts and the three pairs
with identical (x,ν) but distinct component codes. For each pair it checks
the mod-2 functional of Table 3 against the involution and the displayed
difference of the two interior λ vectors. The replay does not
recompute native characters, compact multiplicities or invariant forms.

For each of the 320,206 flags it independently predicts the number of
finite character classes from the trace of the involution and a binary
matrix rank, checks integral lifts and requires this number of distinct
classes. Over the flags with 1, 4, 16, 64 and 256 classes the respective
flag counts are 269,055, 47,250, 3,780, 120 and 1. The weighted total
is 526,471. Of the 40,039 positive regions with proper support, 1,209
are points with no remaining free variable. They are included in their strings.

### The determinant test in §5.3

The same replay checks the two compact keys in each record of
`evidence/windows.gz`, including the phase correction and the inclusive
norm bound. For the ordinary and corrected signed standard coefficients
it computes $a_0c_1-c_0a_1$ directly. The two characters of a unitary
module would agree up to a common sign, so a nonzero determinant
excludes unitarity. The output gives the following counts.

| Support | −2 | −4 | −6 | −8 | Total |
|---|---:|---:|---:|---:|---:|
| Full | 160 | 9 | 0 | 0 | 169 |
| Proper | 28,867 | 675 | 118 | 13 | 29,673 |

The separate multiplicity check uses the first disagreement. The
second multiplicity space has both signs in 84 full-support and 575
proper-support cases. [SIGNATURES.md](SIGNATURES.md) explains the
root-by-root test for combining inward limits in Lemma 5.1 and the
real-root parity, exterior factors and elimination in Lemma 5.2.

### Map of the calculations

| Paper | Computation | Expected result |
|---|---|---|
| §§3–5 | `src/census.py` enumerates regular lifts, independent zero sets and the forced zeros on the support | 526,471 regular parameters, 130,393 full and 71,693 proper anchors |
| §5 | `reproduce.py` matches the external unitary entries in the exact lattice quotient | 279 full and 3,853 proper interior records |
| §§5–6 | `src/restricted.py` and `src/action.py` check exclusions on full support | 69,387 pencil, 31,329 parity, 28,832 local, 397 tree and 169 form exclusions |
| §6 | `reproduce.py` and `src/action.py` check nonvanishing | 228 nonzero index coefficients and 51 action certificates |
| §§4, 7 | `src/levi.py` and `src/strings.py` test compact types and simultaneous walls | 2,156 character and 3,853 other positive interiors, 1,894 vanishing regions over these interiors |
| §7 | `src/strings.py` checks the other proper anchors | 29,673 indefinite forms and 87 empty target sets |

### External unitarity input

The paper uses the [Atlas project's unitary dual results](https://liegroups.org/unitary-dual.html)
for the identified entries of S. D. Miller's file. The repository includes
the 4,132 parameter records used, with source line numbers and digests.
The replay reconstructs each trimmed source line and checks its digest.
Absence from the file plays no role in an exclusion. The full external
file is unnecessary for the default replay. To check an original copy,
including its file digest, run

```sh
python3 -B reproduce.py --miller /path/to/candidate_for_all_unitary_alcoves.at
```

## Recompute underlying inputs

These optional commands replace individual recorded inputs by fresh
calculations for comparison. They can take substantially more time and
memory than the offline replay. Run them separately. Keep all temporary
files outside the repository.

### Atlas

Use **[Atlas 2.0](https://liegroups.org/software.html) (Axis 2.1)** for all
the commands below. Build the [project revision](https://github.com/jeffreyadams/atlasofliegroups/tree/936c9b4ac949cf5955537f8dbd23bbf173586ad5)
and use the matching script library from the same checkout.

Set the two paths to the executable and its
script directory. These examples use a POSIX shell.

```sh
ATLAS=/path/to/atlas
SCRIPTS=/path/to/atlas-scripts
python3 -B atlas/native.py "$ATLAS" "$SCRIPTS" index 0
python3 -B atlas/native.py "$ATLAS" "$SCRIPTS" levi 60
```

The first example recomputes a recorded nonzero index coefficient.
Use the `case` of any `index` row in `FS279.csv`. The second computes the
ordinary branch and the branch of the Hermitian form through the same
inclusive height. It compares every compact highest weight, its height,
its multiplicity and both coefficients of the form. Use the `row` identifier
in `levi.csv.gz`. To check all 3,853 such branches in one Atlas session, run

```sh
python3 -B atlas/native.py "$ATLAS" "$SCRIPTS" levi all > ../branches.log
```

This calculation can require substantial memory. To check a subset, run
individual row numbers in separate processes.
Each command prints the native output and requires a final `PASS`.
The templates `index.at` and `branch.at` are populated by this driver.

To export and check the regular blocks, run

```sh
"$ATLAS" --no-prompt --path="$SCRIPTS" < atlas/regular.at > ../regular.log
python3 -B atlas/check_regular.py < ../regular.log
```

The check requires the complete blocks, compares both descent tests and
matches all parameters modulo the exact lattice relation of §3. The other
standalone Atlas programs use the same redirection convention.

| Atlas input | Records to retain | Comparison |
|---|---|---|
| `theta.at` | X | support and involution in `theta.gz` |
| `grading_torus.at` | TF | compact grading input in `grading_torus.log.gz` |
| `closed.at` | B, F | closed flags and projections in `flags.gz` |
| `full.at` | ROW | full translations in `full.csv.gz` by block and lift |
| `proper.at` | NATIVE | proper translations in `proper.csv.gz` by block, lift and zero mask |

The reproduction environment is identified by the `reproduction` field in
[sources.json](evidence/sources.json). We rechecked the regular blocks
and the 3,853 branches used in the tables with this build. For each branch
we compared the two coefficients of the Hermitian form with the earlier
record and checked their sum against the ordinary multiplicity. We also
exported all 320,206 involutions and gradings again with this build,
compared them with the recorded inputs and reran both sign projections
below. The provenance fields distinguish historical inputs from the
build used for these checks. Only Atlas 2.0 is needed.

### Check the worked examples

Run the following in the same shell after setting `ATLAS` and `SCRIPTS`
above. The first command uses the included records. The next two
obtain a fresh Atlas transcript and check its complete tagged output.

```sh
python3 -B src/examples.py
"$ATLAS" --no-prompt --path="$SCRIPTS" < atlas/examples.at > ../examples.log 2>&1
python3 -B src/examples.py ../examples.log
```

* In §5.3, the record with `row=605` in `signs_proper85.csv.gz` is checked by native
  branching of both the Levi irreducible and its form. At heights 9 and
  10 both ordinary multiplicities are one. The signatures are opposite.
* For the §6 example with `x=91995`, Atlas supplies the exact parameter
  and its lowest type. Python reconstructs all eight dominant neighbors,
  checks that 23 and 30 have equal eigenvalues but are incomparable,
  keeps the five at or above the minimum and computes the rational
  bound $1148/2899$ under the unitarity hypothesis. It checks the PRV
  weight and the two different dominant representatives at norm squared
  312. The classification table retains its original tree exclusion.
* For `x=27575` the irreducible branch goes through height 588,
  including the endpoint. Its support meets the 135 distinct spin
  targets in just one weight of multiplicity one, in odd parity.
  Native branching of the invariant form gives both signs. These
  computations identify the invariant line. Since the infinitesimal
  character equals the compact half sum, the square formula in §2.2
  rules out every other summand. The entire cohomology is a single
  copy of the trivial Lie algebra type in odd parity.

These are checks on existing rows. None is added to the count.
For the proofs and the data layout see [SIGNATURES.md](SIGNATURES.md).

### Check the flag fibers and the complete lowest-type sets

```sh
python3 -B atlas/check_fibers.py > ../fibers.at
"$ATLAS" --no-prompt --path="$SCRIPTS" < ../fibers.at > ../fibers.log 2>&1
python3 -B atlas/check_fibers.py ../fibers.log
python3 -B atlas/check_lowest.py 0 130393 > ../lowest.at
"$ATLAS" --no-prompt --path="$SCRIPTS" < ../lowest.at > ../lowest.log 2>&1
python3 -B atlas/check_lowest.py 0 130393 ../lowest.log
```

The first check compares the parabolic projections of the parameter
and the chosen closed flag for 87 empty lists, 3,853 positive Levi
branches and 29,673 proper-support form witnesses. The 87 projection
values in `evidence/empty_fibers.txt` are also used offline. The second
check compares 265,088 lowest types, including ties. Its arguments
are zero-based positions in `full.csv.gz` with the end excluded.
For a small test replace `130393` by `20` in both Python commands.
To split the full check, generate adjacent ranges, run each Atlas
input separately and supply all logs to the final command for the
full interval.

### Lowest types and indefinite forms

The C++ driver combines the calculation kernels used for the three
projections below. It reads the frozen root and orbit data directly.
Use a 64-bit Linux environment, GCC with C++17 support and zlib development
headers. Keep assertions and signed overflow checks enabled.

```sh
g++ -std=c++17 -O3 -fsanitize=signed-integer-overflow -fsanitize-undefined-trap-on-error src/restrict.cpp -lz -o ../restrict
python3 -B src/restricted.py ../restrict lowest --limit 20
python3 -B src/restricted.py ../restrict proper --limit 3
python3 -B src/restricted.py ../restrict full --limit 2
```

Remove `--limit N` from a command to compare the entire corresponding
collection. The three modes check respectively the 130,393 lowest-type
sets, the 29,673 proper-support sign pairs and the 169 full-support sign pairs.
Of the proper-support pairs, 21,831 are computed in a proper Levi and
7,842 in the ambient group. The last two modes recover both standard
coefficients and compact
multiplicities, including the negative part. Check the exit status and
the number printed after `PASS`. An interrupted run proves nothing about
the unprocessed rows.
