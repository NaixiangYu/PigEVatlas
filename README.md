# PigEVatlas

Conserved and Tissue-Specific RNA and Protein Cargos of Small Extracellular Vesicles From 120 Tissue Sites Across 34 Organs in a Single Pig  
DOI: [10.1002/jev2.70374
        
        ]

## Contents

- `SmallRNA_pipeline.sh` — small RNA-seq quantification (exceRpt v5.0.0)
- `Transcriptome_pipeline.sh` — RNA-seq and ONT transcriptome quantification
- `Proteome_pipeline.sh` — proteome quantification (MaxQuant v2.4.11.0)
- `mqpar_new.xml` — MaxQuant parameter file

## License

This repository is licensed under the GNU General Public License v3.0 (GPL-3.0).
`SmallRNA_pipeline.sh` is adapted from exceRpt v5.0.0 and modified in 2025 for porcine small RNA-seq analysis. See `LICENSE` for full terms.

## Notes

Scripts are provided as-is for reproducibility. Paths and sample IDs are hardcoded for the original computing environment and should be adapted before rerunning.
