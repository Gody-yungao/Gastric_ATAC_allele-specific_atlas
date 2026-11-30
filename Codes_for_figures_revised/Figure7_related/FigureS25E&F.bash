#####################################
############FigureS25E&F#############
#####################################
cd /data1/gy/ATACseq_RWAS/GC_candidate_region_final_CHN100K/chr4:48072992-48073492/GATA_CUTTag/20261024/deeptools/bigwig
################################################peak center heatmap
mkdir -p "/data1/gy/ATAC_for_review/FigureS25E&F/output"
conda activate /Public/gaoyun/miniconda3/envs/CUTTag
cd /data1/gy/ATAC_for_review/FigureS25E&F/output
#####################################GATA4
computeMatrix reference-point --referencePoint center -p 30 \
              -b 2500 -a 2500 \
              -S MKN45-CT-IgG.bw \
                 AGS-CT-IgG.bw \
                 MKN45-CT-GATA4-rep1.bw \
                 MKN45-CT-GATA4-rep2.bw \
                 AGS-CT-GATA4-rep1.bw \
                 AGS-CT-GATA4-rep2.bw \
              -R /data1/gy/ATACseq_RWAS/GC_candidate_region_final_CHN100K/chr4:48072992-48073492/GATA_CUTTag/20261024/diff_peak/GATA4/MKN45vsAGS_GATA4_diff_peaks_CUTTag_all_with_normreadcounts.bed \
              --skipZeros \
              -o ../peak_heatmap/MKN45vsAGS_GATA4.consensuspeak.gz \
              --outFileSortedRegions ../peak_heatmap/MKN45vsAGS_GATA4.consensuspeak.bed
plotHeatmap -m ../peak_heatmap/MKN45vsAGS_GATA4.consensuspeak.gz \
            --missingDataColor 1 \
            --colorList 'white,#4A4A4A' 'white,#4A4A4A' \
                        'white,#398B70' 'white,#398B70' \
                        'white,#61B096' 'white,#61B096' \
            --heatmapHeight 2 \
            --regionsLabel "GATA4 consensus peak" \
            -out MKN45vsAGS_GATA4.consensuspeak.heatmap.pdf \
            --samplesLabel "MKN45 IgG" "AGS IgG" \
                           "MKN45 GATA4 rep1" "MKN45 GATA4 rep2" \
                           "AGS GATA4 rep1" "AGS GATA4 rep2" \
            --plotFileFormat pdf --dpi 720
##FigureS25E

#####################################GATA6
computeMatrix reference-point --referencePoint center -p 30 \
              -b 2500 -a 2500 \
              -S MKN45-CT-IgG.bw \
                 AGS-CT-IgG.bw \
                 MKN45-CT-GATA6-rep1.bw \
                 MKN45-CT-GATA6-rep2.bw \
                 AGS-CT-GATA6-rep1.bw \
                 AGS-CT-GATA6-rep2.bw \
              -R /data1/gy/ATACseq_RWAS/GC_candidate_region_final_CHN100K/chr4:48072992-48073492/GATA_CUTTag/20261024/diff_peak/GATA6/MKN45vsAGS_GATA6_diff_peaks_CUTTag_all_with_normreadcounts.bed \
              --skipZeros \
              -o ../peak_heatmap/MKN45vsAGS_GATA6.consensuspeak.gz \
              --outFileSortedRegions ../peak_heatmap/MKN45vsAGS_GATA6.consensuspeak.bed
plotHeatmap -m ../peak_heatmap/MKN45vsAGS_GATA6.consensuspeak.gz \
            --missingDataColor 1 \
            --colorList 'white,#4A4A4A' 'white,#4A4A4A' \
                        'white,#C95A4D' 'white,#C95A4D' \
                        'white,#E0816C' 'white,#E0816C' \
            --heatmapHeight 2 \
            --regionsLabel "GATA6 consensus peak" \
            -out MKN45vsAGS_GATA6.consensuspeak.heatmap.pdf \
            --samplesLabel "MKN45 IgG" "AGS IgG" \
                           "MKN45 GATA6 rep1" "MKN45 GATA6 rep2" \
                           "AGS GATA6 rep1" "AGS GATA6 rep2" \
            --plotFileFormat pdf --dpi 720
##FigureS25F