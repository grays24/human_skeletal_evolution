Human Skeletal Evolution: Gene Expression and Regulatory Sequence Analysis 

Project Overview:
This project investigates gene expression and upstream regulatory sequence differences between humans, chimpanzees, and gorillas. Using RNA-seq data and comparative genomic analysis, the study examines allele-specific expression and sequence conservation to explore potential regulatory differences associated with human skeletal evolution.

Methods
 - RNA-seq analysis: Used R and DESeq2 to compare genome-wide and allele-specific gene expression.
- Sequence analysis: Used Python and MAFFT to extract, align, and compare 2 kb upstream sequences across species. 

Repository Contents
- files/ -RNA-seq count data and metadata
- gene_sequences/ - Selected gene sequences
- upstream_alignments/ - Multiple sequence alignments
- results/ -Analysis outputs and figures
- scripts/ -R and Python analysis scripts

Large raw sequencing files and reference genomes are excluded from this repository. 

References

GokhmanLabOrganization. (n.d.). The gene regulatory evolution of the human skeleton [Computer software]. GitHub. https://github.com/GokhmanLabOrganization/the_gene_regulatory_evolution_of_the_human_skeleton

Yan, Y., Mishol, N., Lange, K., et al. (2026). The gene regulatory evolution of the human skeleton (human-chimp and human-gorilla hybrid cells) [Data set]. Gene Expression Omnibus (GSE316892). https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE316892

Yan, Y., Mishol, N., Lange, K., et al. (2026). The gene regulatory evolution of the human skeleton (massively parallel reporter assay) [Data set]. Gene Expression Omnibus (GSE316891). https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE316891