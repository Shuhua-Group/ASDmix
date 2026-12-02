# Manual for ASDmix

ASDmix is the software implementation of the ASD (Ancestry Switch Distance) framework, which infers admixture topology from ancestry switches identified through local ancestry inference (LAI).

## Input Files

Ancestry switches can be obtained from LAI tools such as *RFMix 2* or *FLARE*. The input format follows *HierarchyMix* and *HiMWA*. Each row is tab-separated and contains five columns with no header:

1. Genetic distance of the start point (Morgans)
2. Genetic distance of the end point (Morgans)
3. Ancestry label
4. Admixed haplotype index
5. Chromosome label

Example from `sample_3Anc.seg`:

```text
0           0.00206014  A  hap0  1
0.00206014  0.02295261  B  hap0  1
0.02295261  0.04620342  C  hap0  1
0.04620342  0.05399383  B  hap0  1
0.05399383  0.06704619  A  hap0  1
0.06704619  0.08149263  B  hap0  1
```

Four-population examples are provided in `sample_SA.seg` for stepwise admixture (SA) and `sample_HA.seg` for hierarchical admixture (HA).

## Workflow of ASD

Three-population topologies are inferred directly using ASD₃. Four-population topologies are reconstructed using ASD₃-based stepwise reconstruction by default, with ASD₄ optionally applied as a symmetry-based refinement when the inferred topology indicates an HA topology. Bootstrap resampling can optionally be performed to estimate support ratios for inferred topologies before generating the final output.

## Running ASD

ASD can be executed using a single command line.

For three-population admixture:

```bash
python main.py --input sample/sample_3Anc.seg --output sample_3Anc
```

For four-population admixture using ASD₄ mode:

```bash
python main.py --input sample/sample_HA.seg --mode asd4 --output sample_HA_asd4
```

With optional arguments for bootstrap analysis and tract-length filtering:

```bash
python main.py --input sample/sample_3Anc.seg --output sample_3Anc_b100 --bootstrap 100 --lower 0.005
```

## Output Files

The following example shows the output file `sample_3Anc_b100.txt`, inferred from `sample_3Anc.seg`:

```text
3Anc infer
Best model: (A,B)C
---------------------------------
(A,B)C  stat:   1.1217950225180227
(A,C)B  stat:  42.359420234218305
(B,C)A  stat:  42.677633179364
-----------------------------------------
Bootstrapping details
Bootstrapping support ratio for Best Model:100.0% (100/100)
-----------------------------------------
Bootstrapping support ratios:
(A,B)C: 100.00% (100/100)
```

The first part reports the best model. The remaining sections provide detailed statistical values and support ratios for all possible models.

## Arguments and Options

| Argument | Type | Description | Note |
| --- | --- | --- | --- |
| `--input` | string | Input file name | Required |
| `--output` | string | Output file prefix | Optional; default: `out` |
| `--lower` | float | Lower bound used to discard short tracts | Optional; default: `0` |
| `--bootstrap` | int | Number of bootstrap replicates | Optional; default: `0` |
| `--mode` | string | Four-population inference mode | Optional; default: `asd3` |
| `-h` | — | Print the help message | — |

## Notes

By default, ASD uses ASD₃ for both three- and four-population inference. ASD₄ is an optional mode based on a symmetry construction and is recommended for HA topologies when admixture proportions are unbalanced. When proportions are nearly balanced, ASD₄ may perform poorly. ASD₃ and ASD₄ can also be used in combination to provide flexible inference for scenarios involving more ancestral populations.

## Questions and Troubleshooting

Questions and suggestions are welcome. Please contact Yuhan Yang at [yhyang22@m.fudan.edu.cn](mailto:yhyang22@m.fudan.edu.cn).
