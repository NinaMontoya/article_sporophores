### ANALISIS QIIME2-ESPOROFOROS ###

# DEMUX DE CADA LIBRERIA CON INDEX DISTINTO
qiime demux emp-paired --i-seqs 108.qza --m-barcodes-file metadata108.txt --m-barcodes-column BarcodeSequence --output-dir demux108 --p-no-golay-error-correction

# EXPORTAR SECUENCIAS DE CADA LIBRERIA Y OBTENER ARCHIVOS PARA FASTQC
qiime tools export --input-path demux_110/per_sample_sequences.qza --output-path demux_export110

# OBTENER CALIDAD DE LAS SECUENCIAS 
fastqc demux_export108/secuences/*.fastq.gz -o fastqc_108

# IMPORTAR SECUENCIAS OBTENIDAS DE CADA LIBRERIA A QIIME
- NOTA
- SE SUGIERE IMPORTAR TODAS LAS SECUENCIAS EN UN MISMO ARCHIVO PARA HACER SOLO UN DADA Y EVITAR ELIMINACION DE SINGLETONES DOBLES, AL UNIR TODO EN UN ARCHIVO, LOS SINGLETONES SE ELIMINAN DE TODO EL CONJUNTO, Y NO DE UN SOLO INDEX. 
- El manifest debe ser txt, no csv. Debe contener en la primera fila el sample-id,  en la segunda columna, la ruta completa del forward (forward-absolute-filepath) y en la tercera columna, la ruta completa del reverse (reverse-absolute-filepath). 

# IMPORTAR SECUENCIAS A QIIME2 
qiime tools import --type 'SampleData[PairedEndSequencesWithQuality]' --input-path manifest.txt --output-path demux_import_all --input-format PairedEndFastqManifestPhred33V2 

# ELIMINAR PRIMERS
qiime cutadapt trim-paired --i-demultiplexed-sequences demux_import_all.qza  --p-front-f CCTACGGGNGGCWGCAG --p-front-r GACTACHVGGGTATCTAATCC --o-trimmed-sequences trimmed_all

# VISUALIZAR CALIDAD DE SECUENCIAS
qiime demux summarize --i-data trimmed_all.qza --o-visualization trimmed_all.qzv

# DENOISING CON TODAS LAS SECUENCIAS EN UN SOLO ARCHIVO 
qiime dada2 denoise-paired --i-demultiplexed-seqs trimmed_all.qza --p-trunc-len-f 0 --p-trunc-len-r 0 --output-dir dada_overlap --p-pooling-method 'pseudo' --p-min-overlap 100

# OBSERVAR ESTADÍSTICAS 
qiime metadata tabulate --m-input-file dada_overlap/denoising_stats.qza --o-visualization dada_overlap/denoising_stats.qzv

# OBSERVAR TABLA
qiime feature-table summarize --i-table dada_overlap/table.qza --o-visualization dada_overlap/table.qzv 

# ASIGNACIÓN TAXONÓMICA
qiime feature-classifier classify-sklearn --i-reads dada_overlap/representative_sequences.qza --i-classifier silva-138-99-trained-classifier-V3V4.qza --o-classification taxonomia_overlap.qza 

# VISUALIZACIÓN
qiime taxa barplot --i-table dada_overlap/table.qza --i-taxonomy taxonomia_overlap.qza --m-metadata-file metadata_esporoforos.txt --o-visualization barplot_taxonomy_overlap.qzv

# FILTRAR TABLA
qiime taxa filter-table --i-table dada_overlap/table.qza --i-taxonomy taxonomia_overlap.qza --p-exclude mitochondria,chloroplast --o-filtered-table table_overlap_filtered.qza

# FILTRAR SECUENCIAS
qiime feature-table filter-seqs --i-data dada_overlap/representative_sequences.qza --i-table table_overlap_filtered.qza --o-filtered-data seqs_filter_overlap.qza

# EXPORTAR TABLA
qiime tools export --input-path table_overlap_filtered.qza --output-path table_overlap_filtered

# EXPORTAR TAXONOMÍA
qiime tools export --input-path taxonomia_overlap.qza --output-path taxonomia_overlap

# CONVERTIR TABLA BIOM A TXT
biom convert -i table_overlap_filtered/feature-table.biom -o table_overlap_filtered/table_overlap_filtered.txt --to-tsv --header-key taxonomy


### PICRUST PARA PERFILES FUNCIONALES ###

# EXPORTAR SECUENCIAS EN FORMATO FASTA
qiime tools export --input-path table_overlap_filtered.qza --output-path table_overlap_filtered2

# EXPORTAR TABLA EN FORMATO BIOM
qiime tools export --input-path table_overlap_filtered.qza --output-path table_overlap_filtered2  

#NOTA: Picrust necesita como archivo de entrada, secuencias representativas en formato fasta y otutable en formato biom.

# ACTIVAR AMBIENTE DE PICRUST2
conda activate picrust2

# CORRER PICRUST2
picrust2_pipeline.py -s seqs_representativas/dna-sequences.fasta -i table_overlap_filtered/feature-table.biom -o picrust2_esporoforos

# AGREGAR DESCRIPCION DE RUTAS
add_descriptions.py -i picrust2_esporoforos2/EC_metagenome_out/pred_metagenome_unstrat.tsv.gz -m EC -o picrust2_esporoforos2/EC_metagenome_out/pred_metagenome_unstrat.description.tsv.gz

add_descriptions.py -i picrust2_esporoforos2/pathways_out/path_abun_unstrat.tsv.gz -m METACYC -o picrust2_esporoforos2/pathways_out/path_abun_unstrat.description.tsv.gz

# DESACTIVAR AMBIENTE DE PICRUST2
conda deactivate
