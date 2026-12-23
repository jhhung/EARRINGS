# EARRINGS

EARRINGS is an efficient and accurate adapter trimmer that entails no a priori adapter sequences for both single- and paired-end NGS reads.

## Information

EARRINGS is a more powerful and capable successor of [PEAT](https://github.com/jhhung/PEAT), which is now deprecated.

Like PEAT, EARRINGS adapts [skewer](https://github.com/relipmoc/skewer) 0.2.2 for single-end read trimming; the changes made to skewer are listed at the top of `include/EARRINGS/skewer/main.hpp`.

## Requirement

- A C++20 compiler, e.g. GNU g++ 11 or higher
- cmake [3.10.0](https://cmake.org/download/) or higher to build EARRINGS
- python [3.7](https://www.python.org/downloads/) or higher as well as [numpy](https://numpy.org/) and [pandas](https://pandas.pydata.org/) packages for the benchmarking

## Build

```sh
# In root directory of repository
> mkdir build
> cd build
> cmake .. -DBUILD_TESTS=OFF -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=../stage
> cmake --build . --target install
> ./EARRINGS -h
```

### **Q&A**

Q: Failed while compiling and get the error message about ```fatal: unable to access 'https://github.com/PhoebeWangintw/hunter.git/': Could not resolve host: github.com;```.\
A: Please make sure your connection to ```github.com`` is clear, especially for the user who lives inside the GFW of China.

Q: How do I change my default GUN GCC compiler?\
A: To change default gcc and g++ version with 8.0 as example:\
```
# This environment setting works in the current session only.
export CC=/Path/Locate/To/The/gcc-8
export CXX=/Path/Locate/To/The/g++-8
```

## Read Before Execution

This note is written for Single-End mode usage, including the special skewer mode.
<!-- smallRNA mode is disabled (2026-12-23): it fails without a terminal and its choice of seed length does not work. Kept for whoever wants to fix it (code under #if 0 in src/EARRINGS.cpp). Was: including two other special modes: smallRNA and skewer. -->

### Residual of 5' end adapter

Some datasets keep a few bases of the 5' adapter (or template-switching bases) before the insert. In Paired-End mode both adapters are handled through cross-comparison. In Single-End mode EARRINGS detects the most common 5' length (up to ***--max_5adapter_len***, default 5) and removes it from every read; ***--variable_5end*** chooses it per read when it is not equally long in every read. Known 5' or 3' tags (UMIs, random bases, linkers) are not detected as such: declare them with ***-5*** / ***-3***, so that they are removed (and with ***--record_tags*** kept) instead of being left on the insert. Check the reported 5' length and the warnings in the log for a new protocol.

<!-- smallRNA mode is disabled (2026-12-23): it fails without a terminal and its choice of seed length does not work. Kept for whoever wants to fix it (code under #if 0 in src/EARRINGS.cpp).
### TDMD as 3' end adapter

When using the smallRNA mode, your reads are generally short and EARRINGS usually sets the seed length between 18-25. A short seed length significantly affects accurate adapter detection, especially when your data is rich in TDMD (Target-directed miRNA degradation). In TDMD, there may be a large amount of tailing in the small RNA reads that cannot be aligned on the genome, increasing the likelihood of being misjudged as part of the adapter. Therefore, different seed lengths alignments are performed to determine which adapter provides the best trimming result when using the smallRNA mode. However, not every dataset is ideal; thus it's important to confirm whether tails are being misjudged as adapters when processing small RNA. Failure to address this issue can lead to loss of TDMD information and biased results.
-->

## Execution

There are 4 modes to execute EARRINGS: **build**, **single**, **paired** and **skewer**.
<!-- smallRNA mode is disabled (2026-12-23): it fails without a terminal and its choice of seed length does not work. Kept for whoever wants to fix it (code under #if 0 in src/EARRINGS.cpp). Was: 5 modes, with **smallRNA**. -->

Build mode generates an index for the source reference sequence (e.g., the entire genome, a chromosome, a collection of panel genes, [GreenGenes](http://greengenes.secondgenome.com/) for meta-genomics etc.) of the **single-end** reads. The index is **not** used for trimming paired-end reads.

Single mode and paired mode are used for single-end reads and paired-end reads respectively. Both of these two modes can auto-detect file types. ([.fa](https://en.wikipedia.org/wiki/FASTA_format)/[.fq](https://en.wikipedia.org/wiki/FASTQ_format), and their [.gz](https://en.wikipedia.org/wiki/FASTQ_format#General_compressors) or [.bam](https://en.wikipedia.org/wiki/Binary_Alignment_Map)/[.ubam](http://129.130.90.13/ion-docs/GUID-C202F9D0-386F-412D-97F9-E4DB77F1BB6E.html))

Outputs are written next to the ***-o*** prefix, whose directory must already exist. BAM input also writes temporary files to a private directory under ***$TMPDIR*** (***/tmp*** if unset), removed when the run finishes; set ***TMPDIR*** to a disk with enough space for large inputs, e.g. ***TMPDIR=/data/tmp ./EARRINGS single ...***.

### **Build**

Before conducting single-end adapter trimming, **one has to prebuild the index** once for a specific reference which is the source of the target reads.

```sh
# ./EARRINGS build -r [ref_path] -p [index_prefix]
> ./EARRINGS build -r hg38_chr1.fa -p earrings_hg38_chr1
> ./EARRINGS build -r 16S_rRNA_panel.fa -p 16S_rRNA_panel
```

The sequences are named by the ID of their FASTA header, the text before the first space or tab (`>chr1 dna:chromosome` is `chr1`), which is also the reference name in `--sam` output. The IDs must be unique; `build` stops with an error otherwise and leaves an existing index untouched. An index built by an earlier version is refused with an "incompatible version" error: build it again.

Build mode parameters

- Required
  - -r [ --ref_path ] arg</br>
  Path to the reference sequence, which is the source of reads.
  - -p [ --index_prefix ] arg</br>
  An user-defined index prefix for index table.
- Optional
  - -h [ --help ]</br>
  Display help message and exit.
  - --sa_intv arg</br>
  Override the auto-picked SA_INTV (suffix-array sampling interval). Must be a power of two. By default, SA_INTV is chosen automatically from the reference's total size.

### **Single-End**

In single-end mode, EARRINGS first detects adapter then feeds the detected adapter to skewer.

```sh
# ./EARRINGS single -p [index_prefix] -1 [input_file]
> ./EARRINGS single -p earrings_idx -1 input1.fq
> ./EARRINGS single -p earrings_idx -1 input1.fq.gz
```

Single-End mode parameters

- Required
  - -p [ --index_prefix ] arg</br>
  The index prefix for pre-built index table.
  - -1 [ --input1 ] arg</br>
  The file path of Single-End reads.
- Optional
  - Utils
    - -h [ --help ]</br>
    Display help message and exit.
    - -t [ --thread ] arg (=1)</br>
    The number of threads used to run the program.
  - Input / Output
    - -o [ --output ] arg</br>
    The file prefix of Single-End FastQ output. Defaults to the input file name without its directory and extensions (e.g. ***data/S15_1.fastq.gz*** gives ***S15_1***), so the trimmed reads go to ***S15_1.fastq-trimmed.fastq*** and its log to ***S15_1.fastq-trimmed.log*** in the working directory.
  - Extract seeds / Alignment
    - -d [ --seed_len ] arg (=50)</br>
    A read aligns only if it matches the reference over at least ***--seed_len*** contiguous bases, counting the part of the first ***--max_5adapter_len*** bases that still matches (so a short insert with no 5' adapter is not lost to it). This seed allows 1 mismatch at most, or none if ***--no_mismatch*** is set. The sequence after the first mismatch past the seed is reported as a tail.</br>
    It's recommended to set this to 18 for very short reads like **miRNA**, otherwise, it is recommended to set to 50. To read the tails of trimmed miRNA reads from ***--sam*** on a genome, 19 is safer: an 18-nt match there is often found by chance.
    - -e [ --no_mismatch ]</br>
    By default, EARRINGS can tolerate 1 error base at most if be set as true, this flag can disable this mismatch toleration mechenism.
    - -M [ --max_align ] arg (=10)</br>
    Maximum number of candidates used in seed finding stage. Reads exceeding this are treated as too repetitive and dropped. Pass 0 to remove this cap (still bounded by an internal safety ceiling).
  - Assemble adapter
    - -f [ --prune_factor ] arg (=0.03)</br>
    Prune factor used when assembling adapters using the de-brujin graph. Kmer frequency lower than this value will be skipped.
    - --sensitive</br>
    By default, minimum number of kmers must exceed 10 during assembly adapters. However, if user have confidence that the dataset contains adapters, sensitive mode would be more suitable.</br>
    Under sensitive mode, minimum number of kmers (***--prune_factor***) would not be restricted.
    - --max_5adapter_len arg (=5)</br>
    Maximum possible length of the 5' end adapter (the bases before the insert that are not declared with ***-5***). 0 keeps every read from its first base (for reads known to start with the insert).
    - --variable_5end</br>
    The 5' part before the insert (5' adapter remnant, 5' tags, template-switching bases) is not equally long in every read: choose each read's 5' length within 3 bases of the detected one, from how the reads' insert starts and 5' parts agree. Learns from all reads, which adds one pass over the input. With ***-5***, 5' tags of a read with a shorter 5' part are padded with N on the left. With ***--sam***, each read's own 5' length is used. Off by default: on reads whose 5' part is already fixed it changes about 0.01-0.04% of the reads.
    - --fix_ext_len arg (=0)</br>
    Tolerate a mismatch inside the matched region. After a repaired mismatch, keep the match if it runs at least this many more bases, even when it then stops before the read end (0: off, the match must reach the read end). A smaller value rescues more reads whose error is near the end of the match, but also accepts more chance matches, mainly against large genomes. A larger value is stricter, but cannot rescue errors within this many bases of the end. Intended for inserts whose adapter is already removed; on reads that still carry an adapter it can extend a match a few bases into the adapter by chance. A suitable value depends on the read length, the reference size and the error rate, so check it on your own data, e.g. by aligning shuffled copies of the reads as a negative control. When enabled, consider requiring a longer minimum match on large references.
    - -k [ --init_kmer_size ] arg (=10)</br>
    The initial size of kmer.
    - -s [ --kmer_step ] arg (=5)</br>
    The step size for increasing kmer.
  - Trimming
    - -m [ --min_length ] arg (=0)</br>
    Skip the read if it is shorter than ***--min_length*** after trimming, i.e. once the adapter and the tags given by ***-5*** / ***-3*** are removed.
  - Adapter setting
    - -a [ --adapter ] arg</br>
    Use this 3' adapter instead of detecting one. An empty string (***-a ""***) means the reads have no 3' adapter, so nothing is trimmed. Without ***-a*** the adapter is detected, and nothing is trimmed if none is found, or if it is in fewer than 0.5% of the reads read for the detection and ***--sensitive*** is not set.
  - Tag structure
    - -5 [ --5_tag_structure ] arg</br>
    The structure between the 5' adapter and the insert. Specify each element as name:length, separated by commas, in the actual order. Each name must be unique, except "UMI", which may appear once in both ***-5*** and ***-3***. Example: "UMI:6,cell_bc:8"
    - -3 [ --3_tag_structure ] arg</br>
    The structure between the insert and the 3' adapter. Specify each element as name:length, separated by commas, in the actual order. Each name must be unique, except "UMI", which may appear once in both ***-5*** and ***-3***. Example: "UMI:6,cell_bc:8"

    By default the tags are only removed from the reads. With ***--record_tags***, the tag named "UMI" is added to the read ID, before the header comment: ***@SRR123.1:ACGTAC length=51***. A UMI declared on both ends (e.g. ***-5 UMI:5 -3 UMI:5*** for 5N + 5N adapters) is joined into one value, 5' part first (***@SRR123.1:ACGTAGGCAT***); a part that could not be read (read too short, or 3' tag extraction disabled) is filled with ***N***, so every read carries a UMI of the same length.

    With ***--record_tags*** and either structure given, the extracted tags are written to ***&lt;output&gt;.tags.tsv***: one row per read, keyed by the original read ID (without the UMI), and one column per tag; an empty cell means the tag could not be read. With a UMI on both ends, the two parts are in ***UMI_5p*** and ***UMI_3p*** and the joined value (as in the read ID) in a last ***UMI*** column.
    - --record_tags</br>
    Keep the content of the tags given by ***-5*** / ***-3***: the UMI goes into the read ID and all tags into ***&lt;output&gt;.tags.tsv***. Without it the tags are only cut off the reads, which is faster (3' tags need no extra pass over the output).

  - Alignment output
    - --sam arg (implicit 0)</br>
    Also write ***&lt;output&gt;.sam*** with each **input (untrimmed)** read's Tailor alignment against the reference, so the 3' soft-clip is the tail plus any 3' tags and adapter. One record per locus, unmapped reads included, in input order. This reruns the search, so it adds time on large files. Bare ***--sam*** covers the whole file; ***--sam N*** stops after about N mapped reads.

### **Paired-End**

```sh
# ./EARRINGS paired -1 [input1] -2 [input2]
> ./EARRINGS paired -1 input1.fq -2 input2.fq
> ./EARRINGS paired -1 input1.fq.gz -2 input2.fq.gz
```

Paired-end mode parameters

- Required
  - -1 [ --input1 ] arg</br>
    The Paired-end reads input file 1.
  - -2 [ --input2 ] arg</br>
    The Paired-end reads input file 2, note that if input file is .bam/.ubam, this parameter has no function.
- Optional
  - Utils
    - -h [ --help ]</br>
    Display help message and exit.
    - -t [ --thread ] arg (=1)</br>
    The number of threads used to run the program.
  - Input / Output
    - -o [ --output ] arg</br>
    The Paired-End FastQ output file prefix; the trimmed reads go to ***&lt;output&gt;_1.fastq*** and ***&lt;output&gt;_2.fastq***. Defaults to the input file 1 name without its directory, extensions and mate marker (***_1***, ***_R1***, ***_R1_001***, ...), plus ***_trimmed*** (e.g. ***data/S15_R1.fastq.gz*** gives ***S15_trimmed_1.fastq*** and ***S15_trimmed_2.fastq*** in the working directory).
  - Assemble adapter
    - -f [ --prune_factor ] arg (=0.03)</br>
    Prune factor used when assembling adapters using the de Bruijn graph. Kmer frequency lower than the prune factor will be skipped.
    - --sensitive</br>
    By default, minimum number of kmers must exceed 10 during assembly adapters. However, if user have confidence that the dataset contains adapters, sensitive mode would be more suitable.</br>
    Under sensitive mode, minimum number of kmers (***--prune_factor***) would not be restricted.
  - Trimming
    - -m [ --min_length ] arg (=0)</br>
    Skip the read if the length of the read is less than this value.
    - -M [ --rc_thres ] arg (=0.7)</br>
    Mismatch threshold applied in reverse complement scan.
    - -s [ --ss_thres ] arg (=0.9)</br>
    Mismatch threshold applied in gene portion check.
    - -S [ --as_thres ] arg (=0.8)</br>
    Mismatch threshold applied in adapter portion check.
  - Adapter setting
    - -a [ --adapter1 ] arg (=AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC)</br>
    Alternative adapter 1 if auto-detect mechanism fails.
    - -A [ --adapter2 ] arg (=AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTA)</br>
    Alternative adapter 2 if auto-detect mechanism fails.

<!-- smallRNA mode is disabled (2026-12-23): it fails without a terminal and its choice of seed length does not work. Kept for whoever wants to fix it (code under #if 0 in src/EARRINGS.cpp).
### **Small-RNA**

In the special small RNA single-end mode, EARRINGS first detects the adapter by trying different seed lengths and then feeds the detected adapter to skewer (default as sensitive mode).

```sh
# ./EARRINGS smallRNA -p [index_prefix] -1 [input_file]
> ./EARRINGS smallRNA -p earrings_idx -1 input1.fq
> ./EARRINGS smallRNA -p earrings_idx -1 input1.fq.gz
```
Special Small-RNA Single-End mode parameters

- Required
  - -p [ --index_prefix ] arg</br>
  The index prefix for pre-built index table.
  - -1 [ --input1 ] arg</br>
  The file path of Single-End reads.
- Optional
  - Utils
    - -h [ --help ]</br>
    Display help message and exit.
    - -t [ --thread ] arg (=1)</br>
    The number of threads used to run the program.
  - Input / Output
    - -o [ --output ] arg</br>
    The file prefix of Single-End FastQ output. Defaults to the input file name without its directory and extensions (e.g. ***data/S15_1.fastq.gz*** gives ***S15_1***), so the trimmed reads go to ***S15_1.fastq-trimmed.fastq*** and its log to ***S15_1.fastq-trimmed.log*** in the working directory.
  - Extract seeds / Alignment
    - -s [ --min_seed_len ] arg (=21)</br>
    Use the same parameters as ***--seed_len*** in Single-End mode, but set the minimum seed length for the range to try different seed lengths to detect adapters for small RNA reads.</br>
    It's recommended to set this from 18 to 25 for very short reads like **miRNA**.
    - -d [ --max_seed_len ] arg (=25)</br>
    Use the same parameters as ***--seed_len*** in Single-End mode, but set the maximum seed length for the range to try different seed lengths to detect adapters for small RNA reads.</br>
    It's recommended to set this from 18 to 25 for very short reads like **miRNA**.
    - -e [ --no_mismatch ]</br>
    By default, EARRINGS can tolerate 1 error base at most if be set as true, this flag can disable this mismatch toleration mechenism.
    - -M [ --max_align ] arg (=10)</br>
    Maximum number of candidates used in seed finding stage. Reads exceeding this are treated as too repetitive and dropped. Pass 0 to remove this cap (still bounded by an internal safety ceiling).
  - Trimming
    - -m [ --min_length ] arg (=0)</br>
    Skip the read if the length of the read is less than ***--min_length*** after trimming.
  - Adapter setting
    - -a [ --adapter ] arg (=AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC)</br>
    Alternative adapter if auto-detect mechanism fails.
-->

### **Skewer**

In the special Skewer single-end mode, EARRINGS will not automatically detect any adapter. It will only use the user-provided adapter for trimming via Skewer (default as sensitive mode).

```sh
# ./EARRINGS skewer -p [index_prefix] -1 [input_file]
> ./EARRINGS skewer -1 input1.fq -a adapter_seq
> ./EARRINGS skewer -1 input1.fq.gz -a adapter_seq
```

Special Skewer Single-End mode parameters

- Required
  - -1 [ --input1 ] arg</br>
  The file path of Single-End reads.
  - -a [ --adapter ] arg</br>
  Adapter squence for trimming.
- Optional
  - Utils
    - -h [ --help ]</br>
    Display help message and exit.
    - -t [ --thread ] arg (=1)</br>
    The number of threads used to run the program.
  - Input / Output
    - -o [ --output ] arg</br>
    The file prefix of Single-End FastQ output. Defaults to the input file name without its directory and extensions (e.g. ***data/S15_1.fastq.gz*** gives ***S15_1***), so the trimmed reads go to ***S15_1.fastq-trimmed.fastq*** and its log to ***S15_1.fastq-trimmed.log*** in the working directory.
  - Trimming
    - -m [ --min_length ] arg (=0)</br>
    Skip the read if the length of the read is less than ***--min_length*** after trimming.

## Run Simulation

The simulation is carried out using a modified version of [pIRS](https://github.com/galaxy001/pirs)
(profile based Illumina pair-end Reads Simulator).</br>
Please build pIRS first before using it:

```sh
> cd simulator/pIRS
> make
```

pIRS simulates Illumina PE reads from a reference genome. In all the benchmarking except real data benchmarking, we use GRCh38 chr1 as reference genome to simulate reads.

One can run the simulation by:

```sh
# python3 script.py [seed] -r [ref_genome] -n [read_num] -m [insert_mean] -std [insert_td] -ad1 [ad1] -ad2 [ad1]
# To generate reads without adapters:
> python3 script.py 0 -r hg38_chr1.fa -n 10000 -m 150 -std 50 -ad1 "" -ad2 ""
# To generate reads with default adapters:
> python3 script.py 0 -r hg38_chr1.fa -n 10000 -m 150 -std 50
```

## Run Benchmarking

Before running benchmarking, please install all the prerequisites and set the locations of all the executions to $PATH:

1. [AdapterRemoval ver. 2.3.0](https://github.com/MikkelSchubert/adapterremoval/tree/v2.3.0)
2. [skewer ver. 0.2.2](https://github.com/relipmoc/skewer/tree/0.2.2)
3. [Cutadapt ver. 2.4](https://github.com/marcelm/cutadapt/tree/v2.4)
4. AKATrim ver. 1.3.3 (no source link now)
5. [Trimmomatic ver. 0.39](http://www.usadellab.org/cms/?page=trimmomatic)
6. [SeqPurge ver. 2019_11](https://github.com/imgag/ngs-bits/tree/2019_11)
7. [fastp ver. 0.20.0 - commit 6ff0ffa](https://github.com/OpenGene/fastp/tree/6ff0ffa5b4ee9968d4369207aca6f31804194533)
8. [atropos ver. 1.1.21 - commit 2b15c77](https://github.com/jdidion/atropos/tree/2b15c778f0ccf1d0fb753e4334fa6dc0048a9ee6)
9. [PEAT ver. 1.2.5](https://github.com/jhhung/PEAT/tree/v1.2.5)
10. [python ver. 3.7 or higher](https://www.python.org/downloads/)
11. [picard 2.23.0](https://github.com/broadinstitute/picard/tree/2.23.0)
12. our modified version of pIRS (see Run Simulation part)

For speed, memory, performance and adapter benchmarking, please download the first chromosome of GRCh38 from UCSC genome browser.
For running real data benchmarking, please download the following four datasets and their corresponding reference genome(.fa) from ncbi.

1. SRR529095: RNA IP-Seq of Argonaute proteins from Homo sapiens
2. SRR014866: miRNA of C.elegans
3. SRR330569: RNA-Seq of Gonads and Carcasses in D. simulans and D. pseudoobscura
4. SRR5000681: ATAC-Seq of Early Embryo replicate in C.elegans

Also, don't forget to install the aligners:

1. Bowtie2 v2.4.1
2. HISAT2 v2.2.0

After that, modify path-related variables in path&#46;py to the path where the downloaded datasets were placed.
Then prebuild indices for the aligners and EARRINGS by running:

```sh
> python3 build_index.py
```

Run real data benchmarking:

```sh
> python3 benchmark_real_data.py
```

Run speed benchmarking:

```sh
> python3 benchmark_speed.py
```

Run memory benchmarking:

```sh
> python3 benchmark_mem_usage.py
```

Run performance benchmarking:

```sh
> python3 benchmark_performance.py
```

Run adapter benchmarking:

```sh
> python3 benchmark_adapter.py
```

## Reference

1. Li, Y.-L., Weng, J.-C., Hsiao, C.-C., Chou, M.-T., Tseng, C.-W., & Hung, J.-H. (2015). PEAT: an intelligent and efficient paired-end sequencing adapter trimming algorithm. BMC Bioinformatics, 16(Suppl 1), S2. doi:10.1186/1471-2105-16-S1-S2</br>
[[paper](https://bmcbioinformatics.biomedcentral.com/articles/10.1186/1471-2105-16-S1-S2)]
[[github](https://github.com/jhhung/PEAT)]
2. Jiang, H., Lei, R., Ding, S.W. and Zhu, S. (2014) Skewer: a fast and accurate adapter trimmer for next-generation sequencing paired-end reads. BMC Bioinformatics, 15, 182.</br>
[[paper](https://bmcbioinformatics.biomedcentral.com/articles/10.1186/1471-2105-15-182)]
[[github](https://github.com/relipmoc/skewer)]
3. Hu, X., et al. (2012) pIRS: Profile-based Illumina pair-end reads simulator, Bioinformatics, 28, 1533-1535.</br>
[[paper](https://academic.oup.com/bioinformatics/article/28/11/1533/267409)]
[[github](https://github.com/galaxy001/pirs)]
4. Chou, M.-T., Han, B. W., Hsiao, C.-P., Zamore, P. D., Weng, Z., and Hung, J.-H. (2015). Tailor: a computational framework for detecting non-templated tailing of small silencing RNAs. Nucleic Acids Res. 43, e109.</br>
[[paper](https://academic.oup.com/nar/article/43/17/e109/2414301)]
[[github](https://github.com/jhhung/Tailor)]

## Citation

Wang et al. EARRINGS: An Efficient and Accurate Adapter Trimmer Entails No a Priori Adapter Sequences. Bioinformatics. Accepted.</br>
[[paper](https://academic.oup.com/bioinformatics/advance-article-abstract/doi/10.1093/bioinformatics/btab025/6103563)]
[[github](https://github.com/jhhung/EARRINGS)]

## Contact

```sh
Jui-Hung Hung <juihunghung@gmail.com>

Ting-Hsuan Wang <phoebewangintw@gmail.com>

Cheng-Ching Huang <ken5112840801@gmail.com>
```
