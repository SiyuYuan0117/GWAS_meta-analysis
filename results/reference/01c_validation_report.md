# Reference validation (2026-11-17T19:40:47Z)

- PASS -- A: SNP allele frequencies agree with Easy2 (fraction within threshold >= min)
- PASS -- B: HapMap3 SNP count equals LDSC tutorial
- PASS -- B: HapMap3 SNPs at same GRCh37 position + alleles in 1000G (build check)
- PASS -- C: LD-score SNP count equals documented (MHC-removed) version
- PASS -- C: no LD-score SNPs inside the MHC region
- PASS -- D: Zenodo LD scores identical to mirror (all chromosomes except 6)
- PASS -- D: Zenodo chr6 identical to mirror's MHC-removed chr6

## A_af_vs_easy2

```json
{
  "n_ours_biallelic_snps": 22112629,
  "n_easy2_snps": 22246090,
  "n_matched_on_position": 22112628,
  "n_allele_consistent": 22112628,
  "n_easy2_effect_allele_is_ALT": 0,
  "n_easy2_effect_allele_is_REF": 22112628,
  "n_allele_mismatch": 0,
  "n_easy2_only": 133462,
  "max_abs_af_diff": 5.0000000000105516e-05,
  "mean_abs_af_diff": 1.694649425991157e-05,
  "n_af_diff_above_threshold": 0,
  "frac_af_within_threshold": 1.0,
  "pearson_r": 0.9999999951389367,
  "threshold": 0.001
}
```

## B_hapmap3

```json
{
  "n_snps_in_list": 1217311,
  "expected_n": 1217311,
  "count_ok": true,
  "n_with_grch37_position": 1184461,
  "n_palindromic": 0,
  "n_found_at_same_position_in_1000G": 1181606,
  "n_same_strand": 1181256,
  "n_mismatch": 350,
  "frac_same_position_and_alleles": 0.9972941278775747
}
```

## C_ldscores

```json
{
  "n_snps": 1290028,
  "expected_n": 1290028,
  "count_ok": true,
  "n_snps_in_mhc": 0,
  "M_5_50_total": 1173569.0
}
```

## D_mirror

```json
{
  "1": {
    "1.l2.ldscore.gz": true
  },
  "2": {
    "2.l2.ldscore.gz": true
  },
  "3": {
    "3.l2.ldscore.gz": true
  },
  "4": {
    "4.l2.ldscore.gz": true
  },
  "5": {
    "5.l2.ldscore.gz": true
  },
  "6": {
    "6.l2.ldscore.gz": true,
    "6_old.l2.ldscore.gz": false
  },
  "7": {
    "7.l2.ldscore.gz": true
  },
  "8": {
    "8.l2.ldscore.gz": true
  },
  "9": {
    "9.l2.ldscore.gz": true
  },
  "10": {
    "10.l2.ldscore.gz": true
  },
  "11": {
    "11.l2.ldscore.gz": true
  },
  "12": {
    "12.l2.ldscore.gz": true
  },
  "13": {
    "13.l2.ldscore.gz": true
  },
  "14": {
    "14.l2.ldscore.gz": true
  },
  "15": {
    "15.l2.ldscore.gz": true
  },
  "16": {
    "16.l2.ldscore.gz": true
  },
  "17": {
    "17.l2.ldscore.gz": true
  },
  "18": {
    "18.l2.ldscore.gz": true
  },
  "19": {
    "19.l2.ldscore.gz": true
  },
  "20": {
    "20.l2.ldscore.gz": true
  },
  "21": {
    "21.l2.ldscore.gz": true
  },
  "22": {
    "22.l2.ldscore.gz": true
  }
}
```
