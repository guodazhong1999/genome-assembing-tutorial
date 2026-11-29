# genome-assembing-tutorial

检查braker3注释结果中存在错误蛋白质序列

    python3 filter_protein.py \
        -i braker.aa \
        -o protein_QC

依据上一步结果剔除gff文件中错误的注释信息

    python3 filter_braker_gff.py \
        -i braker.gff3 \
        -r protein_QC/removed.ids \
        -o braker.clean.gff3

提取校正后的gff文件对应的蛋白质序列

    gffread braker.clean.gff3 -g ragtag.scaffold.fasta -y braker.clean.pep.fa 

检查矫正后的蛋白质序列是否有错误

    python3 filter_protein.py \
        -i braker.aa \
        -o 2nd_protein_QC

标准化基因ID编号

    python3 rename_gff.py \
        -i braker.clean_rename.gff3 \
        -o LMS_tea_genome.final.gff3 \
        -p LMS \
        --start 10 \
        --step 10 \
        --width 6
