# 三、组装分析流程 Assemble-based


###  MEGAHIT组装
conda create -n megahit python=3.7
    # 启动工作环境/安装
    conda install megahit
    # conda install spades
   source activate megahit
## 3.1 组装Assembly

    # 删除旧文件夹，否则megahit无法运行
    rm -rf ~/PRJNA762199/temp/megahit
 #单样本组装
    time megahit -t 9 \
         -1 ~/AUC/temp/qc/ERR688505_1_kneaddata_paired_1.fastq \
         -2 ~/AUC/temp/qc/ERR688505_1_kneaddata_paired_2.fastq \
         -o ~/AUC/temp/megahit
         # --k-min 29 --k-max 141 --k-step 20 --k-list 79 &
         
 # 按照文件中的所欲文件进行组装(分开组装)如果原始数据过大，可采用这个方法
    for i in `tail -n+2 ~/PRJNA762199/metadata.txt|cut -f 1`;do \
    time megahit -t 40 \
         -1 ~/PRJNA762199/temp/qc/${i}_1_kneaddata_paired_1.fastq \
         -2 ~/PRJNA762199/temp/qc/${i}_1_kneaddata_paired_2.fastq \
         -o ~/PRJNA762199/temp/megahit/${i}_megahit; done &
         # --k-min 27 --k-max 191 --k-step 20; done &
    # 按照文件中的所欲文件进行组装(合并组装)
    time megahit -t 30 \
        -1 `tail -n+2 ~/PRJNA762199/selected_samples.txt|cut -f1|sed 's/^/PRJNA762199\/temp\/qc\//;s/$/_1_kneaddata_paired_1.fastq/'|tr '\n' ','|sed 's/,$//'` \
        -2 `tail -n+2 ~/PRJNA762199/selected_samples.txt|cut -f1|sed 's/^/PRJNA762199\/temp\/qc\//;s/$/_1_kneaddata_paired_2.fastq/'|tr '\n' ','|sed 's/,$//'` \
        -o ~/PRJNA762199/temp/binning & 
    # time megahit -t 40 \
    #      -1 `ls ~/AUC/temp/qc/*_1_kneaddata_paired_1.fastq|tr '\n' ','|sed 's/,$//'` \
    #      -2 `ls ~/AUC/temp/qc/*_1_kneaddata_paired_2.fastq|tr '\n' ','|sed 's/,$//'` \
    #      -o ~/AUC/temp/megahit \
    #      -m 0.9 \
    #      --k-min 29 --k-max 141 --k-step 20 --k-list 79 &
# 	time megahit --continue -o former_megahit_out  -m 0.9 &
# 
#     # 组装，10~30m，TB级数据需几天至几周(按照metadata表格进行组装)
#     megahit -t 35 \
#         -1 `tail -n+2 ~/AUC/metadata.txt|cut -f1|sed 's/^/~\/AUC\/temp\/qc\//;s/$/_1_kneaddata_paired_1.fastq/'|tr '\n' ','|sed 's/,$//'` \
#         -2 `tail -n+2 ~/AUC/metadata.txt|cut -f1|sed 's/^/~\/AUC\/temp\/qc\//;s/$/_1_kneaddata_paired_2.fastq/'|tr '\n' ','|sed 's/,$//'` \
#         -o ~/AUC/temp/megahit 
#         --continue &
    # ##也可以使用metaspades进行组装
        # metaspades.py --test#测试数据
        metaspades.py -h # 查看帮助
metaspades.py --test # 运行测试数据
for i in `tail -n+2 ~/AUC/metadata.txt|cut -f 1`;do \
      time metaspades.py -t 40 -m 500 \
      -1 ~/AUC/temp/qc/${i}_1_kneaddata_paired_1.fastq \
      -2 ~/AUC/temp/qc/${i}_1_kneaddata_paired_2.fastq \
      -k 33 \
      -o ~/AUC/temp/metaspades; done &
    # 统计大小通常300M~5G，如果contigs太多，可以按长度筛选，降低数据量，提高基因完整度，详见附录megahit
    seqkit stat temp/megahit/final.contigs.fa
    # 预览重叠群最前6行，前60列字符
    head -n6 temp/megahit/final.contigs.fa | cut -c1-60

    # 备份重要结果
    mkdir -p ~/AUC/result/megahit/
    ln -f temp/megahit/final.contigs.fa result/megahit/
    # 删除临时文件
    rm -rf ~/AUC/temp/megahit/*_megahit/intermediate_contigs


### QUAST评估IM
#conda 安装 quast
conda install quast
 
    # QUAST评估，生成report文本tsv/txt、网页html、PDF等格式报告
    for i in `tail -n+2 ~/PRJNA762199/metadata.txt|cut -f 1`;do \
    time  quast.py ~/PRJNA762199/temp/megahit/${i}_megahit/final.contigs.fa \
      -o ~/PRJNA762199/result/megahit/quast/${i}_quast -t 20; done &

    # (可选) megahit和metaspades比较
    quast.py --label "megahit,metapasdes" \
        result/megahit/final.contigs.fa \
        result/metaspades/contigs.fasta \
        -o result/quast

    # (可选)metaquast评估，更全面，但需下载相关数据库，受网速影响可能时间很长(经常失败)
    # metaquast based on silva, and top 50 species genome, 18min
    time metaquast.py result/megahit/final.contigs.fa \
      -o result/megahit/metaquast
### 3.2 基因注释/基因预测、去冗余和定量Gene prediction, cluster & quantitfy

# 第一种用prokka进行注释
# 安装prokka
conda create -y -n prokka python=3.7
source activate metagenome_env
source activate prokka
conda install -c bioconda prokka
conda install prokka
conda install -c conda-forge -c bioconda -c defaults prokka


# 进行运行多个样本
for i in `tail -n+2 ~/PRJNA762199/metadata.txt|cut -f 1`;do \
time prokka ~/PRJNA762199/temp/megahit/${i}_megahit/final.contigs.fa \
--outdir ~/PRJNA762199/temp/prokka/${i}_prokka \
--prefix mg --metagenome --kingdom Archaea,Bacteria,Mitochondria,Viruses \
--force --cpus 20; done &

# 允许单个样本
time prokka ~/AUC/temp/megahit/ERR688505_megahit/final.contigs.fa \
--outdir ~/AUC/temp/prokka/ERR688505_prokka \
--prefix mg --metagenome --kingdom Archaea,Bacteria,Mitochondria,Viruses \
--force --cpus 20 &
##第二种用prodigal
### metaProdigal基因预测Gene prediction

    # 输入文件：组装的序列 result/megahit/final.contigs.fa
    # 输出文件：prodigal预测的基因序列 temp/prodigal/gene.fa
    # 基因大，可参考附录prodigal拆分基因文件，并行计算
# 因为prodigal不能自动创建文件夹，所以进行单样本预测必须提前建立对应的样本文件
for i in `tail -n+2 ~/PRJNA762199/metadata.txt|cut -f 1`;do \
    time mkdir -p ~/PRJNA762199/temp/prodigal/${i}_prodigal; done
    # prodigal的meta模式预测基因，>和2>&1记录分析过程至gene.log
 for i in `tail -n+2 ~/PRJNA762199/metadata.txt|cut -f 1`;do \   
 time prodigal -i ~/PRJNA762199/temp/megahit/${i}_megahit/final.contigs.fa \
        -d ~/PRJNA762199/temp/prodigal/${i}_prodigal/gene.fa \
        -o ~/PRJNA762199/temp/prodigal/${i}_prodigal/gene.gff \
        -a ~/PRJNA762199/temp/prodigal/${i}_prodigal/gene_protein.fa \
        -p meta -f gff > ~/PRJNA762199/temp/prodigal/${i}_prodigal/gene.log 2>&1; done &
        
      # 此为单样本预测代码
        time prodigal -i ~/PRJNA762199/temp/megahit/SRR15966669_megahit/final.contigs.fa \
        -d ~/PRJNA762199/temp/prodigal/SRR15966669_prodigal/gene.fa \
        -o ~/PRJNA762199/temp/prodigal/SRR15966669_prodigal/gene.gff \
        -p meta -f gff > ~/PRJNA762199/temp/prodigal/SRR15966669_prodigal/gene.log 2>&1 &
    # 查看日志是否运行完成，有无错误
    tail ~/PRJNA762199/temp/prodigal/SRR15966641_prodigal/gene.log
    # 统计基因数量
    seqkit stat ~/PRJNA762199/temp/prodigal/*_prodigal/gene.fa > ~/PRJNA762199/temp/prodigal/stat_results.txt
    # 统计完整基因数量，数据量大可只用完整基因部分
    grep -c 'partial=00' ~/PRJNA762199/temp/prodigal/*_prodigal/gene.fa > ~/PRJNA762199/temp/prodigal/stat_results_full.txt
    # 提取完整基因(完整片段获得的基因全为完整，如成环的细菌基因组)
    for i in `tail -n+2 ~/PRJNA762199/metadata.txt|cut -f 1`;do \
    time grep 'partial=00' ~/PRJNA762199/temp/prodigal/${i}_prodigal/gene.fa | cut -f1 -d ' '| sed 's/>//' > \
    ~/PRJNA762199/temp/prodigal/${i}_prodigal/full_length.id; done &
    
    for i in `tail -n+2 ~/PRJNA762199/metadata.txt|cut -f 1`;do \
    time seqkit grep -f ~/PRJNA762199/temp/prodigal/${i}_prodigal/full_length.id ~/PRJNA762199/temp/prodigal/${i}_prodigal/gene.fa \
    > ~/PRJNA762199/temp/prodigal/${i}_prodigal/full_length.fa; done &
    
    time seqkit stat ~/PRJNA762199/temp/prodigal/*_prodigal/full_length.fa > \
    ~/PRJNA762199/temp/prodigal/stat_full_length.txt

###(重要) 单样本分开组装必须将每个样本的基因注释加上样本名，避免去冗余时被删除
#第一种是prodial的结果代码
for i in `tail -n+2 ~/PRJNA762199/metadata.txt|cut -f 1`;do \
time sed 's/>/>'${i}'_/g' ~/PRJNA762199/temp/prodigal/${i}_prodigal/gene.fa > \
    ~/PRJNA762199/temp/prodigal/${i}_prodigal/mg_gene.fa; done &
 head -n 100 ~/PRJNA762199/temp/prodigal/SRR15966641_prodigal/mg_gene.fa
#第二种是prokka的结果代码
for i in `tail -n+2 ~/PRJNA762199/metadata.txt|cut -f 1`;do \
sed 's/>/>'${i}'_/g' ~/PRJNA762199/temp/prokka/${i}_prokka/mg.ffn > \
    ~/PRJNA762199/temp/prokka/${i}_prokka/mg_modified.ffn; done &
 head -n 100 ~/PRJNA762199/temp/prodigal/SRR15966641_prodigal/mg_modified.ffn

 
 # 将所有的mg_modlified.ffn合并成一个总体的mg.ffn
 #第一种是prodial的结果代码
 cat ~/PRJNA762199/temp/prodigal/*_prodigal/mg_gene.fa > ~/PRJNA762199/temp/prodigal/gene.fa
 #第二种是prokka的结果代码
 time cat ~/PRJNA762199/temp/prokka/*_prokka/mg_modified.ffn > ~/PRJNA762199/temp/prokka/mg.ffn &

### cd-hit基因聚类/去冗余cluster & redundancy

    # 输入文件：prodigal预测的基因序列 temp/prokka/mg.ffn
    # 输出文件：去冗余后的基因和蛋白序列：result/prokka/nucleotide.fa, result/NR/protein.fa

    mkdir -p ~/PRJNA762199/result/NR_prokka
    # aS覆盖度，c相似度，G局部比对，g最优解，T多线程，M内存0不限制
    # 2万基因2m，2千万需要2000h，多线程可加速
    time cd-hit-est -i ~/PRJNA762199/temp/prokka/mg.ffn \
                    -o ~/PRJNA762199/result/NR_prokka/nucleotide.fa \
                    -aS 0.9 -c 0.95 -G 0 -M 0 -T 20 -g 1 &
     #如果是prokka-o生成mg.ffn.nr需要转换一下
     ln temp/NR/mg.ffn.nr result/NR/nucleotide.fa              
    # 统计非冗余基因数量，单次拼接结果数量下降不大，多批拼接冗余度高
    grep -c '>' ~/PRJNA762199/result/NR_prokka/nucleotide.fa
    # (第一种)翻译核酸为对应蛋白序列, --trim去除结尾的*
    seqkit translate --trim ~/PRJNA762199/result/NR_prokka/nucleotide.fa \
        > ~/PRJNA762199/result/NR_prokka/protein.fa 
        
    #（第二种）# 翻译核酸为对应蛋白序列
    # 可以安装EMBOSS
    conda install EMBOSS
    
    time transeq -sequence ~/PRJNA762199/result/NR_prokka/nucleotide.fa -outseq ~/PRJNA762199/result/NR_prokka/protein.fa &
    # 序列名自动添加了_1，为与核酸对应要去除
    sed -i 's/_1 / /' ~/PRJNA762199/result//NR_prokka/protein.fa &
    
    ### salmon基因定量quantitfy

    # 输入文件：去冗余后的基因序列：result/NR/nucleotide.fa
    # 输出文件：Salmon定量：result/salmon/gene.count, gene.TPM
    conda update -n base -c conda-forge conda
    conda create -n salmon python=3.7
    source activate salmon
    conda install salmon==1.10.1 # 安装
    conda update salmon #如果版本太低，可更新
    mkdir -p ~/PRJNA762199/temp/salmon_prokka
    salmon -v # 1.8.0

    # 建索引, -t序列, -i 索引，10s
   time salmon index -t ~/PRJNA762199/result/NR_prokka/nucleotide.fa -p 3 -i ~/PRJNA762199/temp/salmon_prokka/index &

    
    # 定量，l文库类型自动选择，p线程，--meta宏基因组模式, 2个任务并行2个样
    time parallel -j 3 \
          'salmon quant -i ~/PRJNA762199/temp/salmon_prokka/index -l A -p 10 --meta \
           -1 ~/PRJNA762199/temp/qc/{1}_1_kneaddata_paired_1.fastq \
           -2 ~/PRJNA762199/temp/qc/{1}_1_kneaddata_paired_2.fastq \
           -o ~/PRJNA762199/temp/salmon_prokka/{1}.quant' \
       ::: `tail -n+2 ~/PRJNA762199/metadata.txt | cut -f 1` &
    
        # 合并
    mkdir -p ~/PRJNA762199/result/salmon_prokka
    # 合并百万分比TPM
    time salmon quantmerge --quants ~/PRJNA762199/temp/salmon_prokka/*.quant \
        -o ~/PRJNA762199/result/salmon_prokka/gene.TPM &
    # 合并原始reads count值
    time salmon quantmerge --quants ~/PRJNA762199/temp/salmon_prokka/*.quant \
        --column NumReads -o ~/PRJNA762199/result/salmon_prokka/gene.count &
    sed -i '1 s/.quant//g' ~/PRJNA762199/result/salmon_prokka/gene.*

    # 预览结果表格
    head -n3  ~/PRJNA762199/result/salmon_prokka/gene.*
    
    ## 3.3 功能基因注释Functional gene annotation

    # 输入数据：上一步预测的蛋白序列 result/NR/protein.fa
    # 中间结果：temp/eggnog/protein.emapper.seed_orthologs
    #           temp/eggnog/output.emapper.annotations
    #           temp/eggnog/output

    # COG定量表：result/eggnog/cogtab.count
    #            result/eggnog/cogtab.count.spf (用于STAMP)

    # KO定量表：result/eggnog/kotab.count
    #           result/eggnog/kotab.count.spf  (用于STAMP)

    # CAZy碳水化合物注释和定量：result/dbcan2/cazytab.count
    #                           result/dbcan2/cazytab.count.spf (用于STAMP)

    # 抗生素抗性：result/resfam/resfam.count
    #             result/resfam/resfam.count.spf (用于STAMP)

    # 这部分可以拓展到其它数据库

### eggNOG基因注释gene annotation(COG/KEGG/CAZy)

软件主页：https://github.com/eggnogdb/eggnog-mapper

    # 运行并记录软件版本 下载软件
     source activate megahit
    git clone "https://github.com/eggnogdb/eggnog-mapper.git"
    conda install eggnog-mapper
    emapper.py --version # 2.1.7
    # emapper-2.1.10 / Expected eggNOG DB version: 5.0.2 / 
    # Installed eggNOG DB version: 5.0.2 / (eggnog6在线可以用，本地用不了，还没释放)
    # Diamond version found: diamond version 2.0.15 / 
    # MMseqs2 version found: 13.45111
    download_eggnog_data.py

    # 运行emapper，18m，默认diamond 1e-3
    mkdir -p ~/PRJNA762199/temp/eggnog_prokka
    # #第一种方法
    # time emapper.py -m diamond --no_annot --no_file_comments --data_dir ~/anaconda2/envs/megahit/lib/python3.7/site-packages/data \
    #  --cpu 40 -i ~/AUC/result/NR/protein.fa -o ~/AUC/temp/eggnog/protein.fa --override &
    # 
    # # 比对结果功能注释, real 6s, user 44s 
    # time emapper.py --annotate_hits_table 
    #   ~/AUC/temp/eggnog/protein.fa.emapper.seed_orthologs --no_file_comments \
    #  -o ~/AUC/temp/eggnog/output2 --cpu 40 --data_dir ~/anaconda2/envs/megahit/lib/python3.7/site-packages/data \
    #  --override &
    #第二种方法
    time emapper.py --data_dir ~/anaconda2/envs/megahit/lib/python3.7/site-packages/data \
      -i ~/PRJNA762199/result/NR_prokka/protein.fa --cpu 20 -m diamond --override \
      -o ~/PRJNA762199/temp/eggnog_prokka/output &

    # 格式化结果并显示表头
    grep -v '^##' ~/PRJNA762199/temp/eggnog_prokka/output.emapper.annotations | sed '1 s/^#//' \
      > ~/PRJNA762199/temp/eggnog_prokka/output &
      
      conda install csvtk
    csvtk -t headers -v ~/PRJNA762199/temp/eggnog_prokka/output

    # 生成COG/KO/CAZy丰度汇总表
    mkdir -p ~/PRJNA762199/result/eggnog_prokka
    # 显示帮助
    summarizeAbundance.py -h #(如果不能出帮助的内容，要安装如下的软件环境)
    pip install pandas #()
    # 汇总，7列COG_category按字母分隔，12列KEGG_ko和19列CAZy按逗号分隔，原始值累加
    time summarizeAbundance.py \
      -i ~/PRJNA762199/result/salmon_prokka/gene.TPM \
      -m ~/PRJNA762199/temp/eggnog_prokka/output \
      -c '7,10,12,19' -s '*+,+,+' -n raw \
      -o ~/PRJNA762199/result/eggnog_prokka/eggnog &
    
    sed -i 's#^ko:##' ~/PRJNA762199/result/eggnog_prokka/eggnog.KEGG_ko.raw.txt
    sed -i '/^-/d' ~/PRJNA762199/result/eggnog_prokka/eggnog*
    # eggnog.CAZy.raw.txt  eggnog.COG_category.raw.txt  eggnog.KEGG_ko.raw.txt

## KEGG层级注释整理(想要注释KEGG必须整理现在已有的数据库信息)

# 己整合至EasyMicrobiome中，自己更新请访问 https://www.kegg.jp/kegg-bin/show_brite?ko00001.keg 下载htext
#                                       https://www.genome.jp/kegg-bin/get_htext?ko00001.keg 点击 Download htext下载
   # 手动下载 ko00001.keg  
    # 转换ABCD为列表
    kegg_ko00001_htext2tsv.pl -i ~/db/ko00001.keg -o ~/db/ko00001.tsv
    # 统计行数，2021.1月版55761行，整理后为55103个条目
    wc -l ~/db/ko00001.*
    # 统计各级数量, /54/527/23917
    for i in `seq 1 2 8`;do
        cut -f ${i} ~/db/ko00001.tsv|sort|uniq|wc -l ; done
    # 生成KO编号和注释列表
    cut -f 7,8 ~/db/ko00001.tsv|sort|uniq|sed '1 i KO\tDescription' \
      > ~/db/KO_description.txt
    # KO与通路(Pathway)对应表，用于合并D级为C级
    awk 'BEGIN{FS=OFS="\t"} {print $7,$6}' ~/db/ko00001.tsv | sed '1 i KO\tpathway' \
      > ~/db/KO_path.list


    
    # 添加注释生成STAMP的spf格式
    awk 'BEGIN{FS=OFS="\t"} NR==FNR{a[$1]=$2} NR>FNR{print a[$1],$0}' \
      ~/db/KO_description.txt \
      ~/PRJNA762199/result/eggnog_prokka/eggnog.KEGG_ko.raw.txt | \
      sed 's/^\t/Unannotated\t/' \
      > ~/PRJNA762199/result/eggnog_prokka/eggnog.KEGG_ko.TPM.spf
    head -n 5 ~/PRJNA762199/result/eggnog_prokka/eggnog.KEGG_ko.TPM.spf
    # KO to level 1/2/3
    summarizeAbundance.py \
      -i ~/PRJNA762199/result/eggnog_prokka/eggnog.KEGG_ko.raw.txt \
      -m ~/db/KO1-4.txt \
      -c 2,3,4 -s ',+,+,' -n raw \
      -o ~/PRJNA762199/result/eggnog_prokka/KEGG
     
    # CAZy
    awk 'BEGIN{FS=OFS="\t"} NR==FNR{a[$1]=$2} NR>FNR{print a[$1],$0}' \
       ~/db/CAZy_description.txt ~/PRJNA762199/result/eggnog_prokka/eggnog.CAZy.raw.txt | \
      sed 's/^\t/Unannotated\t/' > ~/PRJNA762199/result/eggnog_prokka/eggnog.CAZy.TPM.spf

    # COG
    awk 'BEGIN{FS=OFS="\t"} NR==FNR{a[$1]=$2"\t"$3} NR>FNR{print a[$1],$0}' \
      ~/db/COG.anno ~/PRJNA762199/result/eggnog_prokka/eggnog.COG_category.raw.txt > \
      ~/PRJNA762199/result/eggnog_prokka/eggnog.COG_category.TPM.spf

### CAZy碳水化合物酶

    # conda activate eggnog
    # 比对CAZy数据库, 用时2~18m
    mkdir -p ~/PRJNA762199/temp/dbcan2_prokka
    cd ~/db/dbCAN2
    # 下载数据库
    wget -P ~/db/dbCAN2 ftp://download.nmdc.cn/tools/meta/dbcan2/CAZyDB.08062022.tar.gz
    tar -xzvf ~/db/dbCAN2/CAZyDB.08062022.tar.gz
    
    # 提取基因家簇对应注释
    grep -v '#' CAZyDB.08062022.fam-activities.txt | sed 's/  //'| \
      sed '1 i CAZy\tDescription' > ~/db/dbCAN2/CAZy_description.txt
      
    # diamond建索引，1G，1-18m
    diamond --version #  2.1.7
    diamond makedb --in CAZyDB.08062022.fa --db CAZyDB.08062022
    # --sensitive慢10倍，dbCAN2推荐e值为1e-102，此处结果3条太少，以1e-3为例演示
    time diamond blastp \
      --db ~/db/dbCAN2/CAZyDB.08062022 \
      --query ~/PRJNA762199/result/NR_prokka/protein.fa \
      --threads 40 -e 1e-102 --outfmt 6 --max-target-seqs 1 --quiet \
      --out ~/PRJNA762199/temp/dbcan2_prokka/gene_diamond.f6 &
    wc -l ~/PRJNA762199/temp/dbcan2_prokka/gene_diamond.f6
    # 整理比对数据为表格 
    mkdir -p ~/PRJNA762199/result/dbcan2_prokka
    # 提取基因与dbcan分类对应表
    format_dbcan2list.pl \
      -i ~/PRJNA762199/temp/dbcan2_prokka/gene_diamond.f6 \
      -o ~/PRJNA762199/temp/dbcan2_prokka/gene.list
    # 按对应表累计丰度，依赖
    summarizeAbundance.py \
      -i ~/PRJNA762199/result/salmon_prokka/gene.TPM \
      -m ~/PRJNA762199/temp/dbcan2_prokka/gene.list \
      -c 2 -s ',' -n raw \
      -o ~/PRJNA762199/result/dbcan2_prokka/TPM
      
      
    # 添加注释生成STAMP的spf格式，结合metadata.txt进行差异比较
    awk 'BEGIN{FS=OFS="\t"} NR==FNR{a[$1]=$2} NR>FNR{print a[$1],$0}' \
       ~/db/dbCAN2/CAZy_description.txt ~/PRJNA762199/result/dbcan2_prokka/TPM.CAZy.raw.txt | \
      sed 's/^\t/Unannotated\t/' \
      > ~/PRJNA762199/result/dbcan2_prokka/TPM.CAZy.raw.spf
      
    head ~/PRJNA762199/result/dbcan2_prokka/TPM.CAZy.raw.spf
    # 检查未注释数量，有则需要检查原因
    grep 'Unannotated' ~/PRJNA762199/result/dbcan2_prokka/TPM.CAZy.raw.spf|wc -l

### CARD耐药基因
# 第一种抗生素抗性基因注释
# CARD在线分析平台：https://card.mcmaster.ca/ 
# 本地软件使用教程: https://github.com/arpcard/rgi
# 参考文献：http://doi.org/10.1093/nar/gkz935

    mkdir -p ~/PRJNA762199/result/card_prokka
    conda install mamba 

    #安装rgi
    wget -c ftp://download.nmdc.cn/tools//conda/rgi.tar.gz
    mkdir -p ~/anaconda2/envs/rgi
    tar -xvzf rgi.tar.gz -C ~/anaconda2/envs/rgi
    # 启动环境
  source activate rgi
    # 初始化环境
    conda unpack
    pip list | grep app.MainBase   #把xxx替换成你的包名即可
    pip install app
    pip install MainBase
     
    rgi main -v # 5.2.1
    
    # ### rgi直接安装
    # conda install --channel bioconda rgi
    # # 6conda install -c conda-forge mamba
    # mamba create -y -n rgi rgi
    # conda activate rgi
    ### rgi版本和数据库部署

    # 查看版本 5.2.1
    rgi main -v
    
    # 数据库部署
    mkdir -p ~/db/card
    cd ~/db/card
    # 下载最新版数据库，3.7M (2023-1-27, 3.2.6)
    wget -c https://card.mcmaster.ca/latest/data
    # 解压后34M
    tar -xvf data ./card.json
    # 加载数据库
    rgi load --card_json card.json
    # 宏基因组分析扩展数据库和加载
    rgi card_annotation -i card.json
    rgi load -i card.json --card_annotation card_database_v3.2.7.fasta
    
    # 简化蛋白ID
    cut -f 1 -d ' ' ~/PRJNA762199/result/NR_prokka/protein.fa > ~/PRJNA762199/temp/card_prokka/protein.fa
    # 这个错误忽略即可，不是报错，没有任何影响  grep: 写错误: 断开的管道
    grep '>' ~/PRJNA762199/result/NR_prokka/protein.fa | head -n 3
    grep '>' ~/PRJNA762199/temp/card_prokka/protein.fa | head -n 3
    # 蛋白层面注释ARG
    time rgi main -i ~/PRJNA762199/temp/card_prokka/protein.fa -t protein \
      -n 9 -a DIAMOND --include_loose --clean \
      -o ~/PRJNA762199/result/card_prokka/protein &
    head -n3 ~/PRJNA762199/result/card_prokka/protein.txt
    
    # 基因层面注释ARG
    cut -f 1 -d ' ' ~/PRJNA762199/result/NR/nucleotide.fa > ~/PRJNA762199/temp/nucleotide.fa
    grep '>' ~/AUC/temp/nucleotide.fa | head -n3
    rgi main -i ~/AUC/temp/nucleotide.fa -t contig \
      -n 9 -a DIAMOND --include_loose --clean \
      -o ~/AUC/result/card/nucleotide
    head -n3 ~/AUC/result/card/nucleotide.txt
    
    # 重叠群层面注释ARG
    #因为我们是分开样本进行注释的，所以我们要讲所有final.contigs.fa合并在一起
    cat ~/AUC/temp/megahit/*_megahit/final.contigs.fa > ~/AUC/temp/megahit/final.contigs.fa
    # 将数据进行整理
    cut -f 1 -d ' ' ~/AUC/temp/megahit/final.contigs.fa > ~/AUC/temp/contigs.fa
    grep '>' ~/AUC/temp/contigs.fa | head -n3
   time rgi main -i ~/AUC/temp/contigs.fa -t contig \
      -n 40 -a DIAMOND --include_loose --clean \
      -o ~/AUC/result/card/contigs &
    head ~/AUC/result/card/contigs.txt
    
#     结果说明：
# - protein.json，在线可视化
# - protein.txt，注释基因列表
# 将得到的Protein.txt与TPM结合起来
# 提取 protein.txt 文件中的第一列数据：
cut -f1 protein.txt > column1.txt
# 使用提取的第一列数据作为筛选条件，筛选 TPM.txt 中的行：
# awk 'FNR==NR{a[$1]; next} $1 in a' column1.txt ~/PRJNA762199/result/salmon/gene.TPM > protein_new.txt
awk 'FNR==NR{a[$1]; next} FNR==1 || $1 in a' column1.txt ~/PRJNA762199/result/salmon_prokka/gene.TPM > protein_new.txt
grep 'SRR15966641_k141_100052' ~/PRJNA762199/result/salmon_prokka/gene.TPM

# 进行可视化
# 可视化所需要的文件便是.json文件
#      time rgi heatmap -i ~/AUC/result/card/ \
#                       -o ~/AUC/result/card/ 
# 
# time rgi heatmap --input ~/AUC/result/card/ \
#     --output ~/AUC/result/card/ -cat gene_family -clus samples


## 抗生素抗性CARD

    # 使用3.1.0和3.1.2均有警告，修改序列名至纯字母数数字也无效
    # WARNING 2021-07-08 08:58:00,478 : Exception : <class 'KeyError'> -> '5141' -> Model(1692) missing in database. Please generate new database.
    # WARNING 2021-07-08 08:58:00,478 : Exception : <class 'KeyError'> -> '5141' -> Model(1692)
    # WARNING 2021-07-08 08:58:00,479 : tetM ---> hsp.bits: 60.8 <class 'float'> ? <class 'str'>

### 抗生素抗性ResFam

# 数据库：<http://www.dantaslab.org/resfams>

# 参考文献：<http://doi.org/10.1038/ismej.2014.106>

    mkdir -p ~/PRJNA762199/temp/resfam_prokka ~/PRJNA762199/result/resfam_prokka
    # 比对至抗生素数据库 1m
# 因为数据库的版本较老，所以使用diamond version=0.8.22
# 重新创建环境，避免两个版本的diamond冲突
     conda create -n diamond python=3.7

        source activate diamond

       conda install diamond=0.8.22
    
    time diamond blastp \
      --db ~/db/resfam/Resfams-proteins.dmnd \
      --query ~/PRJNA762199/result/NR_prokka/protein.fa \
      --threads 20 --outfmt 6 --sensitive \
      -e 1e-5 --max-target-seqs 1 --quiet \
      --out ~/PRJNA762199/temp/resfam_prokka/gene_diamond.f6 &
    # 提取基因对应抗性基因列表
    cut -f 1,2 ~/PRJNA762199/temp/resfam_prokka/gene_diamond.f6 | uniq | \
      sed '1 i Name\tResGeneID' > ~/PRJNA762199/temp/resfam_prokka/gene_fam.list
    # 统计注释基因的比例, 488/19182=2.5%
    wc -l ~/PRJNA762199/temp/resfam_prokka/gene_fam.list  ~/PRJNA762199/result/salmon_prokka/gene.count 
    # 117659/3483941=3.3%
    # 按列表累计丰度
    time summarizeAbundance.py \
      -i ~/PRJNA762199/result/salmon_prokka/gene.TPM \
      -m ~/PRJNA762199/temp/resfam_prokka/gene_fam.list \
      -c 2 -s ',' -n raw \
      -o ~/PRJNA762199/result/resfam_prokka/TPM &
    # 结果中添加FAM注释，spf格式用于stamp分析
    awk 'BEGIN{FS=OFS="\t"} NR==FNR{a[$1]=$4"\t"$3"\t"$2} NR>FNR{print a[$1],$0}' \
      ~/db/resfam/Resfams-proteins_class.tsv  ~/PRJNA762199/result/resfam_prokka/TPM.ResGeneID.raw.txt \
      > ~/PRJNA762199/result/resfam_prokka/TPM.ResGeneID.raw.spf

## 毒力因子数据库VFDB

# 官网：http://www.mgc.ac.cn/VFs/ 数据每周更新
 
    mkdir -p ~/db/vfdb && cd ~/db/vfdb
    # 毒力因子描述文件
    wget -c http://www.mgc.ac.cn/VFs/Down/VFs.xls.gz
    # 核心数据库(1117K)
    wget -c http://www.mgc.ac.cn/VFs/Down/VFDB_setA_pro.fas.gz
    # 完整数据库(4.99M)
    wget -c http://www.mgc.ac.cn/VFs/Down/VFDB_setB_pro.fas.gz
    # 解压
    gunzip *.gz
    # setA 的库为VFDB数据库核心库(set A)，而setB为全库(setB), 其中setA仅包含经实验验证过的毒力基因，
    # 而setB则在setA的基础上增加了预测的毒力基因，选择好数据库后，直接用blast即可完成注释。
    # 建立输出文件夹
    mkdir -p ~/PRJNA762199/result/vfdb_prokka
# 第一个setA数据库
    diamond makedb --in ~/db/vfdb/VFDB_setA_pro.fas --db ~/db/vfdb/VFDB_setA_pro.fas #构建数据库
    time diamond blastp --db ~/db/vfdb/VFDB_setA_pro.fas.dmnd --query ~/PRJNA762199/result/NR_prokka/protein.fa \
                   --out ~/PRJNA762199/result/vfdb_prokka/vf_anno_A.txt & #进行数据库比对注释
# 第二个setB数据库
    diamond makedb --in ~/db/vfdb/VFDB_setB_pro.fas --db ~/db/vfdb/VFDB_setB_pro.fas #构建数据库
    time diamond blastp --db ~/db/vfdb/VFDB_setB_pro.fas.dmnd --query ~/PRJNA762199/result/NR_prokka/protein.fa \
                   --out ~/PRJNA762199/result/vfdb_prokka/vf_anno_B.txt #进行数据库比对注释

# 在注释结果中加入毒力因子信息：查看注释结果发现只显示毒力因子id，没有详细的名称类别等信息
# 我们可以通过把注释结果文件与VFDB_setA_pro.fas进行比对来添加毒力因子的详细信息。


grep "^>" /home/hlli/db/vfdb/VFDB_setB_pro.fas | sed 's/^>//g' > /home/hlli/db/vfdb/VFDB_setB_id.txt

time awk '{print $2}' ~/PRJNA762199/result/vfdb_prokka/vf_anno_A.txt | while read -r line
do
  grep -F "$line" /home/hlli/db/vfdb/VFDB_setA_id.txt >> matches_A.txt
done &

paste ~/PRJNA762199/result/vfdb_prokka/vf_anno_A.txt matches_A.txt > vf_A_detail.txt

awk -F'\t' '{match($NF, /\[([^\]]+)\]/, a); print $0 FS a[1]}' vf_A_detail.txt > output_A.txt

mv output_A.txt vf_A_detail.txt

awk -F'\t' '{match($NF, /\[([^\]]+)\]/, a); print $0 FS a[1]}' vf_B_detail.txt > output_B.txt

mv output_B.txt vf_B_detail.txt



## 提取 vf_anno_A/B.txt.txt 文件中的第一列数据：
cut -f1 vf_anno_A.txt > columnA.txt
# 使用提取的第一列数据作为筛选条件，筛选 TPM.txt 中的行：
# awk 'FNR==NR{a[$1]; next} $1 in a' columnA.txt ~/AUC/result/salmon/gene.TPM > protein_new.txt
awk 'FNR==NR{a[$1]; next} FNR==1 || $1 in a' columnA.txt ~/AUC/result/salmon/gene.TPM > VF_A.txt
grep -wf <(tail -n +2 columnA.txt) ~/AUC/result/salmon/gene.TPM > VF_A.txt
count=$(grep -wcf <(tail -n +2 columnA.txt) ~/AUC/result/salmon/gene.TPM)
echo "匹配到的行数：$count"

                   
# PHI-base数据库从文献中收集经过实验验证了的致病基因和效应基因的序列。
# PHI-base将数据库中基因的表型分为多类：
# 
# 1. Loss of pathogenicity: 导致病原菌致病能力丧失的基因。
# 2. Reduced virulence： 导致病原菌致病能力减弱的基因。
# 3. Unaffected pathogenicity： 对病原菌致病性没有影响的基因。
# 4. Increased pathogenicity (Hypervirulence)： 导致病原致病能力增强的基因。
# 5. Effector (plant avirulence determinant)：致病效应基因。效应基因能直接或间接地让宿主识别病原，并激活植物防御反应机制，导致致病失败。此外，少数效应基因是一些易感宿主致病所必须的基因，大部分易感宿主致病不需要效应基因。
# 6. Enhanced antagonism: 导致植物内生菌表型出症状，病原菌在和宿主互作中占优势。
# 7. Lethal：致死因子。缺少致死基因或减少其表达能导致病原菌无法存活。这类基因的产物是生命所必不可少的。注意该类基因不是直接的致病基因，仅是保证病原生存的基因，和增强病原菌的致病能力没有关系。 
# 8. chemistry_target resistance to chemical: 抗药基因。
# 9. chemistry_target sensitivity to chemical: 感药基因。

# 构建毒力因子数据库
 mkdir ~/db/PHI-base
  cd ~/db/PHI-base
# 数据库文件phi45.fas和phibase45.csv
 grep -v -P "^#" PHI_4.15.fa > phi45.fasta
    # .fas文件首行含有#符号，需要删除，才能构建BLAST数据库。
    
    #这里要用到blast进行数据库的构建，如果没有应该进行安装blast
    conda install blast
    blastn -version
    
    # 建立文件夹
     mkdir ~/AUC/result/PHI
diamond makedb --in ~/db/PHI-base/PHI_4.15.fa --db ~/db/PHI-base/PHI_4.15 #构建数据库
time diamond blastp --db ~/db/PHI-base/PHI_4.15.dmnd --query ~/AUC/result/NR/protein.fa \
                   --out ~/AUC/result/PHI/phi.xml #进行数据库比对注释
# 对全基因组蛋白序列和PHI数据库进行比对后，一条序列可能有多个Hits结果，
# 而每个Hits结果可能有多种表型。为了得到更准确的PHI注释结果，
# 推荐按如下方法进一步分析
cd /home/hlli/AUC/result/PHI
 parsing_blast_result.pl --evalue 0.05 --identity 0.3 --subject-coverage 0.3 \
  --query-coverage 0.3 phi.xml > phi.tab
  # --HSP-num 1 \
  
  
  perl -e '<>; while (<>) { chomp; my @field = split /\t/, $_; $field[1] =~ m/.*#([^\t]+)/; my $annot = $1; my @annot = split /__/, $annot; foreach (@annot) { $annot{$field[0]}{$_} ++; $annot_score{$field[0]}{$_} = $_[11] if $annot_score{$field[0]}{$_} < $_[11];} } foreach my $gene (sort keys %annot) { my @annot = sort { $annot{$gene}{$b} <=> $annot{$gene}{$a} or $annot_score{$gene}{$b} <=> $annot_score{$gene}{$a} } keys %{$annot{$gene}}; print "$gene\t$annot[0]\n"; $stats{$annot[0]}{$gene} = 1; } foreach (sort keys %stats) { my @gene = sort keys %{$stats{$_}}; my $num = @gene; my $gene = join ",", @gene; print STDERR "$_\t$num\t$gene\n"; }' phi.tab > phi.annot 2> phi.stats
  perl -e 'print "geneID\tPhenotype\tReportNum\n"; <>; while (<>) { chomp; my @field = split /\t/, $_; $field[1] =~ m/.*#([^\t]+)/; my $annot = $1; my @annot = split /__/, $annot; foreach (@annot) { $annot{$field[0]}{$_} ++; $annot_score{$field[0]}{$_} = $_[11] if $annot_score{$field[0]}{$_} < $_[11];} } foreach my $gene (sort keys %annot) { my @annot = sort { $annot{$gene}{$b} <=> $annot{$gene}{$a} or $annot_score{$gene}{$b} <=> $annot_score{$gene}{$a} } keys %{$annot{$gene}}; my $max_num = $annot{$gene}{$annot[0]}; print "$gene\t$annot[0]\t$annot{$gene}{$annot[0]}\n"; $stats{$annot[0]}{$gene} = 1; shift @annot; foreach (@annot) { if (($annot{$gene}{$_} / $max_num) >= 0.6) { print "$gene\t$_\t$annot{$gene}{$_}\n"; $stats{$_}{$gene} = 1;} } } foreach (sort keys %stats) { my @gene = sort keys %{$stats{$_}}; my $num = @gene; my $gene = join ",", @gene; print STDERR "$_\t$num\t$gene\n"; }' phi.tab > phi.annot 2> phi.stats 


## 3.4 基因物种注释

    # Generate report in default taxid output
    source activate kraken2
    
    mkdir ~/AUC/temp/binning
   time kraken2 --db ~/db/kraken2 \
      ~/AUC/result/NR/nucleotide.fa \
      --threads 40 \
      --report ~/AUC/temp/binning/NRgene.report \
      --output ~/AUC/temp/binning/NRgene.output &
    # Genes & taxid list
    grep '^C' ~/AUC/temp/binning/NRgene.output|cut -f 2,3|sed '1 i Name\ttaxid' \
      > ~/AUC/temp/binning/NRgene.taxid
    # Add taxonomy
    awk 'BEGIN{FS=OFS="\t"} NR==FNR{a[$1]=$0} NR>FNR{print $1,a[$2]}' \
      ~/db/kraken2/taxonomy.txt \
      ~/AUC/temp/binning/NRgene.taxid \
      > ~/AUC/result/NR/nucleotide.tax
    source activate megahit 
    summarizeAbundance.py \
      -i ~/AUC/result/salmon/gene.TPM \
      -m ~/AUC/result/NR/nucleotide.tax \
      -c '2,3,4,5,6,7,8,9' -s ',+,+,+,+,+,+,+,' -n raw \
      -o ~/AUC/result/NR/tax
      conda deactivate
    wc -l ~/AUC/result/NR/tax*|sort -n

