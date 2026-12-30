[![DOI](https://zenodo.org/badge/github/748104853.svg)](https://doi.org/10.5281/zenodo.25797362)

# Description

This repository contains tools for processing orthogroup assignment tables in a fast, efficient and user-friendly fashion. The main components are:

- `OrthoCode.py`: The main program that encodes orthogroups into plain strings that can be parsed using regular expressions. The main output of this program is a table that includes the most likely origin of each orthogroup given a phylogenetic species tree.
- `get_shared_genes.py`: An ancillary program to interrogate the species tree and the orthogroups table to try and find orthogroups with unusual grouping (i.e. lateral gene transfer)
- `get_one_to_one.py`: A simple script to get pairs of shared genes given two species in the analysis.

# `OrthoCode.py`

> Let's suppose an orthogroups table that looks like this:

|Orthogroup|Species_1    |Species_2    |Species_3           |Species_4|Species_5|
|----------|-------------|-------------|--------------------|---------|---------|
|OG0001    |sp1_a1,sp1_a2|sp2_a1       |sp3_a1,sp3_a2,sp3_a3|         |   sp5_a1|
|OG0002    |             |sp2_b1,sp2_b1|sp3_b1              |sp4_b1   |   sp5_b1|
|OG0003    |sp1_c1       |sp2_c1       |sp3_c1              |         |         |
|OG0004    |             |             |                    |sp4_d1   |   sp5_d1|
|OG0005    |sp1_e1       |             |sp3_e1              |sp4_e1   |   sp5_e1|

> The table shown above can be encoded as a presence/absence matrix such that now it looks like this:

|Orthogroup|Species_1|Species_2|Species_3|Species_4|Species_5|
|----------|---------|---------|---------|---------|---------|
|OG0001    |1        |1        |1        |0        |1        |
|OG0002    |0        |1        |1        |1        |1        |
|OG0003    |1        |1        |1        |0        |0        |
|OG0004    |0        |0        |0        |1        |1        |
|OG0005    |1        |0        |1        |1        |1        |


> Such matrix can be collapsed into a string that can be further processed using regular expressions:

|Orthogroup|Matrix |
|----------|-------|
|OG0001    |`11101`|
|OG0002    |`01111`|
|OG0003    |`11100`|
|OG0004    |`00011`|
|OG0005    |`10111`|

> The next part in the OrthoCode workflow is to match the distribution of orthogroups with a known species tree
>
> In the toy example above, our species can be placed in a phylogenetic tree, each divergence  point (node) is assigned a unique id, numbers in square brackets in the schematic below.
```
                 +--Sp1 [9]
           +-[7]-+
           |     +--Sp2 [8]
     +-[3]-+
     |     |
     |     +--------Sp3 [6]
-[1]-+
     |           +--Sp4 [5]
     +----[2]----+
                 +--Sp5 [4]
```

> OrthoCode determines the most likely origin of an orthogroup based on its distribution along the species tree:

- An orthogroup that is present in all species is likely to have originated at the root of the tree (node 1, the ancestral state)
- An orthogroup that is only present in species 1 and 2, is likely to have originated in the ancestral state of species 1 and 2 (node 7)
- An orthogroup that is exclusive to species 4 is thought to have originated in node 5, that is, species 4 itself.

> This is achieved by building a set of regular expressions at each divergence point to match the species descending from said divergence point:
> 
> In the ancestral state, all species are descendants of node 1, thus, a regular expression `^.....$` should match any orthogroup that has a representative in any of the species. However, `^.....$` can match `10000` (orthogroups exclusive to species 1), which is an incorrect placement. To avoid this, at each divergence point, OrthoCode takes the two immediate lineages, then it builds regular expressions to match descending nodes of said lineages, the strings are then transformed to lists of integers and the sum of the numbers in the matching strings should be at least 2 (one for each of the lineages). That way, at node 1, the first set of patterns is [`^1....$`,`^.1...$`,`^..1..$`] (matching any of species 1, 2 or 3) and the second set of patterns is [`^...1.$`,`^....1$`], any matching orthogroups should have a sum of at least 2: at least one species from each lineage.
>
> In more recent nodes, the regular expressions include blocking patterns, such that at node 2, the only possible patterns are [`^0001.$`,`^000.1$`,`^00011$`], which can instead be summarised as `^000..$`. The resulting orthogroups should also have a sum of at least 2, that is, the orthogroup is present in both species 4 and 5.
>
> Terminal nodes are treated separately, thus creating patterns in the shape of `^10000$`, no sum is performed for such cases.

In the toy example above, our table now includes the ancestral nodes:

|Orthogroup|Matrix |Ancestral node|
|----------|-------|--------------|
|OG0001    |`11101`|Root (node 1) |
|OG0002    |`01111`|Root (node 1) |
|OG0003    |`11100`|Node 3        |
|OG0004    |`00011`|Node 2        |
|OG0005    |`10111`|Root (node 1) |


> The remaining step in the workflow is to assign ancestral nodes to each protein of each species, that way, the user can conduct downstream analyses using the potential origin of the protein as a categorical variable:

`cat species_1.nodes.tsv`

|Accession|Node| Matrix|
|---------|----|-------|
|sp1_a1   |1   |`11101`|
|sp1_a2   |1   |`11101`|
|sp1_c1   |3   |`11100`|
|sp1_e1   |1   |`10111`|

`cat species_2.nodes.tsv`

|Accession|Node| Matrix|
|---------|----|-------|
|sp2_a1   |1   |`11101`|
|sp2_b1   |1   |`01111`|
|sp2_b1   |1   |`01111`|
|sp2_c1   |3   |`10111`|

and so on and so forth.

## Notes on orthogroup placements

Using the toy example above, it becomes immediately obvious that

- An orthogroup that is present in species 1 and 3 but not in 2 is likely to have originated in node 3, with species 2 losing the gene, this however is a simplistic assumption.
- There might be orthogroups that are present only in species 1 and 5, for which there might be at least two explanations:
- - There was a lateral gene transfer between species 1 and 5
- - The orthogroup originated at node 1 and was lost in all lineages except species 1 and 5, it is outside of the scope of OrthoCode to test for this cases, however, we provide an accompanying program that allows the user to test for inconsistent scenarios.

# `get_shared_ogs.py`

To address some of the violations to the assumptions shown above, we designed an ancillary tool `get_shared_ogs.py` in which the user can interrogate the distribution of orthogroups using the species tree as a starting point.

Let's suppose species 1 and 5 are known to exist in the same environment, and lateral gene transfer might not be unusual. In such cases, the distribution of the orthogroup could potentially match `^1...1$`, but OrthoCode assigns such orthogroups to the root node.

To investigate such cases the user can specify in a tsv file what lineages (nodes) should be fixed, included or excluded, then a set of regular expressions is built to match the corresponding orthogroups.

In our toy example, we can build a control file such that:

`cat control_file.tsv`

|name|fixed|include|exclude|
|----|----:|------:|------:|
|lgt |    9|      4|    3,5|

In that scenario we are keeping node 9 (species 1) as a point of reference, we are including node 4 (species 5) but we are excluding any descendant of nodes 3 and 5.

The construction of the regular expression is sequential, first with an unitialised pattern (`^_____$`), then the excluded lineages are declared as `0`s, then the included lineages as `.` and the fixed lineages as `1`. Again to avoid obtaining exclusive genes, the sum of the string should be at least to.

In the example above, the pattern should look like
|Step                      |Pattern  |
|-------------------------:|--------:|
|1. Uninitialised pattern  |`^_____$`|
|2. Excluding nodes 3 and 5|`^0000_$`|
|3. Adding included node 4 |`^0000.$`|
|4. Adding fixed node 9    |`^1000.$`|

The matching orthogroups will be sent to a plain text file "`lgt.idlist`"

## Notes on unusual placement

- The proposed method is straightforward but relies heavily on the definition of fixed/included/excluded nodes, uninitialised values in the final pattern (`^100_.$`) will be converted to `.`, which can bring unexpected results, thus, particular attention should be paid to the control file.
- A user can specify multiple groupings so long as the fixed/included/excluded nodes are properly placed in the control file
- If the grouping is well defined and supported by experimental evidence, no further exploration should be needed, in any other case, a phylogenetic approach or a composition based approach can be useful to tease apart such orthogroups.

# `get_one_to_one.py`

Finally, the user might be interested in having a table with one-to-one pairs of orthologues. Intuitively, the user might just select the columns corresponding to the species of interest, however, this brings the problem of orthogroups containing many-to-many orthologues.

To partially solve this problem we provided as part of OrthoCode a script to process the orthogroups table to produce a more-simple, albeit longer, table. In the following toy example we have a single orthogroup with two genes from species A and three genes from species B.

|Orthogroup|Species A|Species B|
|----------|---------|---------|
|OG0001|Gene_A1,Gene_A2|Gene_B1,Gene_B2,Gene_B3|

After unfolding the orthogroup, the resulting table looks like this

|Species A|Species B|
|---------|---------|
|Gene_A1  |Gene_B1  |
|Gene_A1  |Gene_B2  |
|Gene_A1  |Gene_B3  |
|Gene_A2  |Gene_B1  |
|Gene_A2  |Gene_B2  |
|Gene_A2  |Gene_B3  |

To produce the table, we simply need to run `get_one_to_one.py` on a tsv file containing the orthogroups assignment indicating the species we want in the output

```bash
get_one_to_one.py \
  --tsv_file Orthogroups.tsv \
  --species_a species_1 \
  --species_b species_3 \
  --out_file sp1_sp2.tsv

head sp1_sp2.tsv
```


|species_1|species_2|
|:-------:|:-------:|
|sp1_a1   |sp3_a1|
|sp1_a1   |sp3_a2|
|sp1_a1   |sp3_a3|
|sp1_a2   |sp3_a1|
|sp1_a2   |sp3_a2|
|sp1_a2   |sp3_a3|
|sp1_c1   |sp3_c1|
|sp1_e1   |sp3_e1|


> Please note that the species names should be identical to the ones present in the orthogroups table.

#  Setup

## Requirements

- Python3
- [pandas](https://pandas.pydata.org/)
- [numpy](https://numpy.org/install/)
- [ete3](https://etetoolkit.org/)
- [tqdm](https://pypi.org/project/tqdm/)

## Installation

Clone the repository and put the OrthoCode directory in your `${PATH}` variable, change the permissions of the executables if needed.

```bash
chmod 775 OrthoCode.py get_shared_ogs.py get_one_to_one.py
```

## Test run

If you have all the dependencies installed, you should be able to run OrthoCode with the files provided in the [example](example) directory

```bash
OrthoCode.py \
  --og_tsv_file  Orthogroups.tsv \
  --xcl_tsv_file Orthogroups_UnassignedGenes.tsv \
  --sp_tree_file species_tree.nwk \
  --prefix       example
get_one_to_one.py \
  --tsv_file  Orthogroups.tsv \
  --species_a Plasmodium_falciparum_3D7 \
  --species_b Toxoplasma_gondii_ME49 \
  --out_file  Pf3D7_TgME49.tsv
get_shared_ogs.py \
    --og_tsv_file  example.ancestral_nodes.tsv \
    --control_file control_file.tsv \
    --sp_tree_file species_tree.nwk
```

The code above should produce results similar to the ones present in the [precomputed](example/precomputed/) directory

### Notes

> Keep in mind that in order to run `get_shared_ogs.py` you need to run `OrthoCode.py` beforehand.
> - OrthoCode needs to produce the matrices for each orthogroup
> - OrthoCode will produce an image of the species tree with the node ids, the control file cannot be built without the node ids.
> 
> `get_one_to_one.py` can be run separately as it does not take the phylogeny into account.
>
> **The code presented here does not replace phylogenetic inference**, however it can be extremely useful for teasing appart genes whose origin might be associated with lateral gene transfer.