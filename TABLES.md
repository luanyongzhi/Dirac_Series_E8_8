# Electronic tables for the classification of the Dirac series of split E8

The theorem uses the connected linear real group `E8_s`, with simple nodes numbered from 0. This distribution contains the classification and the finite records used by the proof. It omits the original multi-million-row Miller input, the Atlas installation and the project's historical runs.

## Reading the answer

`series6288.csv` gives 279 single parameters followed by 6,009 families. Vectors are in ambient fundamental coordinates. In particular `twice_nu` stores **2ν**. The two kinds of rows have different numbering. For `FS`, `record` is the zero-based identifier of the parameter in `FS279.csv`. A string is identified by its interior orbit and relative character class.

For a string, start with `IC_base`. Leave the coordinates on `support_nodes` fixed. The set E of zeros outside the support must be a subset of `available_exterior_zeros`. No pair of zeros, internal or external, may form an edge of the diagram. The edges are 02, 13, 23, 34, 45, 56 and 67. Exclude E if it contains any one set in `minimal_forbidden_sets`. All other exterior coordinates vary independently through the positive integers. For the resulting Λ take λ = λ_base + Λ − IC_base and keep x and ν fixed. The region counts refer to choices of E.

For example, row `x176c0` permits either 5 or 7 to vanish alone. It forbids their simultaneous vanishing, even though 5 and 7 are nonadjacent. The file `walls914.csv` expands the forbidden sets to one row per set. The final three fields there retain source annotations. The proof uses the simultaneous wall test in Section 4.

For a normalized final parameter at fixed x and Λ, `component` is the least bit mask of λ − Λ modulo the image of 1 − θₓ over the field of two elements. The exact lattice equivalence is explained in Section 3. The mask of a set is the sum of 2^i for its nodes. All row and chamber indices start at zero except original source line numbers. In particular one must retain the finite Cartan character in the three pairs in Table 3.

The orbit, continuous part, infinitesimal character and full lattice class agree for all 4,132 cited inputs. The 279 fully supported rows and 23 proper interior rows have identical λ vectors in the two files. The other 3,830 proper interiors use different representatives of the same class modulo (1 − θₓ)X. Use Section 3 when comparing them.

## Reading the evidence directory

Gzip files can be opened directly with Python's standard `gzip` module. CSV vectors use brackets or parentheses. File locations and row indices refer to the same release. Match entries by their parameter, with the infinitesimal character and relative class retained. The row index in a file is local to its own enumeration.

| File | Contents and use |
|---|---|
| `sources.json` | Reproduction version, original census and Levi versions, source hashes and the Atlas statement on the unitarity of the Miller entries. |
| `examples.txt` | Tagged Atlas records for §5.3 (identifier `P 605`) and the examples at x=27575 and 91995. All other console output and spaces have been removed. |
| `empty_fibers.txt` | For each of the 87 empty lists in order, the ordinal, parameter flag, closed flag and common maximal projection from Atlas. |
| `regular.csv.gz` | Three integral blocks at ρ. Each lift carries its KGB number, character code, support S and allowed translation set U. Use the stored block and row numbers to join it to the two decision tables. |
| `theta.gz` | The `X` records give KGB number, support mask and the action of θ on row vectors. |
| `unitary_input4132.csv` | The identified Atlas inputs used for unitarity. The role distinguishes the 279 fully supported entries from 3,853 positive interiors. The digest is of the trimmed Miller source line. No inference of nonunitarity is made by absence. |
| `full.csv.gz` | All 130,393 retained full-support anchors. `member` points to the case identifier in `FS279.csv`. Other decisions use a pencil, lowest-type parity, separation or a form. |
| `lowest.csv.gz` | The actual lowest types for each retained full-support parameter. Z is the zero mask. |
| `separators.jsonl.gz` | Integer rows for the separation tests of Section 6. The ordering convention is given below. |
| `force51.jsonl.gz` | Ordered nonvanishing certificates for the 51 entries where an index test alone is inconclusive. For the other 228 entries the root-level file `FS279.csv` gives a single nonzero index coefficient and its weight γ in ambient coordinates. |
| `index228.gz` | One Atlas output record per case, prefixed by the case number. The fields after E8TERM give the coefficient, ambient highest weight, compact fundamental coordinates and dimension. |
| `grading_torus.log.gz` | The TF records used with the involutions in the C++ calculations. |
| `windows.gz` | Each row gives F or P, the sign-table row identifier, width and extra bound, then two standard keys. Each key has height, orbit, weight, ordinary coefficient and phase-adjusted signed coefficient. These four coefficients give the determinant of §5.3. The C++ calculation separately recovers the ordinary compact multiplicity. |
| `proper.csv.gz` | All 71,693 proper anchors. `member` and `wall` are the surviving and vanishing regions over the positive interiors. `form` and `empty` are the two exclusions over all other interiors. |
| `signs_full85.csv.gz` and `signs_proper85.csv.gz` | The 169 and 29,673 pairs used in §5.3. The first compact type has signature (1,0). The second has a nonzero negative part and may also have a positive part. J specifies the group or the enlarged Levi. Match `row` to the identifier in `windows.gz` with prefix F or P respectively, irrespective of line position. |
| `levi.csv.gz` | For the 3,853 noncharacter positive interiors, the embedded Levi parameter, closed flag, inclusive height bound and occurring compact types from the ordinary branch. The field `source` identifies the original batch. The digest `branch_sha256` covers the Atlas header, the two branch sizes and all compact types, including height, both coefficients of the Hermitian form and ordinary multiplicity. See `atlas/native.py` for the normalization. The other 2,156 positive interiors have one-dimensional inducing modules. |
| `empty87.csv` | The enlarged Levi and closed flag for the final 87 empty target sets, joined to the anchor by block and lift together with Z. |
| `flags.gz` | The `B` records carry the noncompact labels and cross actions at closed flags. The `F` records identify the flags over a projected parabolic. |
| `chambers.json` and `interiors.csv` | The first file stores the columns wωᵢ and the noncompact masks C_w for the 135 compact-dominant chambers. For each positive interior the second lists contributing chambers and the exterior parts of their masks in the same order. A single mask must contain E. Chamber indices and Atlas closed flag numbers have separate orderings. The base_flag column fixes the choice of representative used to print the tables. The replay checks its fibre. Only admissible exterior zeros enter comparisons at a singular weight. |

## Integer witness conventions

For a `pencil` row the witness contains an ambient weight μ, the step n, the spin index and the resulting squared norm. Spin indices for this test and for `force51` use the ascending lexicographic order of the 135 doubled orthogonal D8 spin weights. For a `local` or `tree` row the witness is the doubled orthogonal D8 starting weight. The orthogonal coordinates have ρ_c = (7,6,5,4,3,2,1,0) and 2β = (1,1,1,1,1,1,1,1). The eight compact simple labels of Section 2 are read in the order 8, 6, 4, 1, 2, 5, 3, 7 for the conventional D8 chain and its two end nodes. These eight positions are numbered starting at one.

A separator has the form `[row, squared_norm, tree]`. When `row` is −1 use the starting weight and the squared norm of the infinitesimal character. A nonnegative `row` points to `full.csv.gz` and takes its norm from that record. A vertex is `[twice_mu, sparse_row, children]`. Each sparse pair gives a zero-based index and its integer coefficient. Enumerate the even-minus sign vectors 2α in descending order of the pair ((ρ_c,2α),2α), using lexicographic order for the vector. Only indices 0 through 63 are needed since opposite rows are negatives.

A nonvanishing certificate has the form `[case, twice_bottom, operations, stops]`. Each stop specifies a doubled weight, pencil step and spin index. In the ordered operations a sparse row gives operation (a) of the nonvanishing lemma and `top` gives operation (b). The final deleted edge at the specified lowest type also permits (b). These records are used solely for nonvanishing.

## Provenance

The [Atlas project statement on the unitary dual](https://liegroups.org/unitary-dual.html) supplies the external unitarity input. The census and the other finite tests are the calculations described in the paper. The data in this release are extracts of those completed calculations. The SHA-256 manifest covers the programs, tables, documentation and supporting records in this repository.

The `projection_check` values in `sources.json` bind the signed records to
the two C++ runs by output content. In each support class, sort the data
lines by their integer row number, use one ASCII space between fields and
one LF after each record, and omit the ending `END` line. The Python
replay reconstructs these lines from the standard keys, the two highest
weights and the positive and negative dimensions. This comparison
does not replace the C++ calculation.
