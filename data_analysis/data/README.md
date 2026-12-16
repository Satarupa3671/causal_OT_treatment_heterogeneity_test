# Data for the starting-wage application

The data files are not included in this repository. Put them in this folder, `data_analysis/data/`, before running the application of Section 5 and Appendix G. The simulations do not use them.

| File | Read by | Source |
|---|---|---|
| `author/public.dat` | `R/paired_wages.R` | the New Jersey and Pennsylvania fast-food survey of Card and Krueger (1994), archive `njmin.zip`, https://davidcard.berkeley.edu/data_sets/njmin.zip |
| `author/njmin.zip` | `check_application.R` (checksum only) | the same archive, kept so that its checksum can be checked |
| `author/codebook` | not read | the same archive; it documents the columns of `public.dat` |
| `m_wage.dta` | `R/paired_wages.R` | a Stata version of the same Card and Krueger (1994) survey data, with the 410 restaurants and the variables `nj`, `co_owned`, `wage_st` and `wage_st2` |

## Getting the files

Download `njmin.zip` from the address above and extract it into `author/`:

```bash
cd data_analysis/data
mkdir -p author
cp /path/to/njmin.zip author/
unzip author/njmin.zip public.dat codebook -d author
```

Then place `m_wage.dta` in this folder. The analysis reads the starting wages and the ownership indicator from `m_wage.dta` and checks them against `public.dat`: every one of the 410 rows must agree in state, ownership and both starting wages, up to 1e-6 for the Stata storage precision. It stops otherwise. The complete wage pairs give 243 franchise-owned and 127 company-owned restaurants.

## Checking the files

From this folder, compare the files with the checksums of the files used for the paper:

```bash
shasum -a 256 -c SHA256SUMS
```

Each file must report `OK`. `run_data_analysis.R` repeats this check with MD5 checksums before it starts.

## Citation

Card, D. and Krueger, A. B. (1994). Minimum wages and employment: A case study of the fast-food industry in New Jersey and Pennsylvania. *American Economic Review*, 84(4), 772–793. https://davidcard.berkeley.edu/papers/njmin-aer.pdf
