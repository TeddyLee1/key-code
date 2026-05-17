### 分箱Binning

    # 加载运行环境
    cd ${wd}
    source activate metawrap2
    metawrap -v # 1.3.2
    
    # 输入文件为contig和clean reads
    # 调用三大主流binning程序cococt, maxbin2, metabat2，8p线程2h，24p耗时1h
    # nohup 和 & 保证任务在后台不被中断，2h~30h
    time metawrap binning -o ~/PRJNA762199/temp/binning2 \
    -t 20 -a ~/PRJNA762199/temp/binning_megahit/final.contigs.fa \
     --metabat2 --maxbin2 --concoct \
    ~/PRJNA762199/seq_binning/SRR*.fastq &
    
    time metawrap binning -o ~/PRJNA762199/temp/binning2 \
    -t 40 -a ~/PRJNA762199/temp/binning_megahit/final.contigs.fa \
     --concoct \
    ~/PRJNA762199/seq_binning/SRR*.fastq &
    
      
      time nohup metawrap binning -o ~/CRC_bing/temp/binning \
      -t 50 -a ~/CRC_bing/temp/megahit/final.contigs.fa \
      --metabat2 --maxbin2 \
      ~/CRC_bing/temp/seq/ERR*.fastq &
    # 运行过程记录见 nohup.out
    tail nohup.out
    /bin/rm -f nohup.out

### 分箱提纯Bin refinement

    # 8线程2h， 24p 1h20m
    /bin/rm -rf temp/bin_refinement
    mkdir -p ~/PRJNA762199/temp/bin_refinement
  time metawrap bin_refinement \
      -o ~/PRJNA762199/temp/bin_refinement \
      -A ~/PRJNA762199/temp/binning/metabat2_bins/ \
      -B ~/PRJNA762199/temp/binning/maxbin2_bins/ \
      # -C temp/binning/concoct_bins/ \
      -c 70 -x 5 -t 30 &
    # 统计高质量Bin的数量，10个
    wc -l ~/PRJNA762199/temp/bin_refinement/metawrap_70_10_bins.stats
    # 分析比较图见 temp/bin_refinement/figures/

### 分箱定量Bin quantify

    # 耗时3m，系统用时10m，此处可设置线程，但salmon仍调用全部资源
    time metawrap quant_bins -b ~/PRJNA762199/temp/bin_refinement/metawrap_70_10_bins -t 20 \
      -o ~/PRJNA762199/temp/bin_quant -a ~/PRJNA762199/temp/binning_megahit/final.contigs.fa \
      ~/PRJNA762199/seq_binning/SRR*.fastq &
    # 文件名字改变
    # 结果包括bin丰度热图`temp/bin_quant/bin_abundance_heatmap.png`
    # 原始数据位于`temp/bin_quant/bin_abundance_table.tab`
    ls -l ~/PRJNA762199/temp/bin_quant/bin_abundance_heatmap.png
    

time cat ~/PRJNA762199/seq_binning/SRR*_1.fastq > ~/PRJNA762199/seq_binning/all_1.fq
time cat ~/PRJNA762199/seq_binning/SRR*_1.fastq > ~/PRJNA762199/seq_binning/all_2.fq
# 提纯的bin再组装进一步改善结果，8核，100G内存，用时43m
time metawrap reassemble_bins -o ~/PRJNA762199/temp/reassemble_bins \
-1 ~/PRJNA762199/seq_binning/all_1.fq \
-2 ~/PRJNA762199/seq_binning/all_2.fq -t 40 -m 100 \
-c 50 -x 10 -b ~/PRJNA762199/temp/bin_refinement/metawrap_70_10_bins &
# 结果统计见`temp/reassemble_bins/reassembled_bins.stats`，
# `temp/reassemble_bins/reassembly_results.png`，比对重组装前
# 后的变化，N50、这完整度和污染率均有改进。
# `temp/reassemble_bins/reassembled_bins.png`展示CheckM对bin
# 评估结果的可视化。
# 重组装分箱定量Bin quantify
 time metawrap quant_bins -b ~/CRC_bing/temp/reassemble_bins/reassembled_bins -t 60 \
      -o ~/CRC_bing/temp/reassembled_bin_quant -a ~/CRC_bing/temp/megahit/final.contigs.fa \
      ~/CRC_bing/temp/seq2.0/ERR*.fastq
    
 ## 重组装 bin物种注释
# Taxator-tk 进行每条contig物种注释，再估计bin整体的物种，# 11m
time metawrap classify_bins -b ~/PRJNA762199/temp/reassemble_bins/reassembled_bins \
-o ~/PRJNA762199/temp/reassemble_classify_bins -t 30 &

# 注释结果见`~/CRC_bing/temp/temp/classify_bins/bin_taxonomy.tab`

## 重组装Bin功能注释
# 基于prokka基因注释，4m
time metaWRAP annotate_bins -o ~/PRJNA762199/temp/annotate_bins -t 30 \
-b ~/PRJNA762199/temp/reassemble_bins/reassembled_bins/ &
# 每个bin基因注释的gff文件见 `FUNCT_ANNOT/bin_funct_annotations`

## MetaWRAP单样本分箱Single sample binning(可选Opt)

多样本受硬件、计算时间限制无法完成时，需要单样本组装、分箱。有时想进一步提高某些高丰度菌组装质量，减少污染和杂合度，也可以开展单样本组装。

**设置全局线程、并行任务数和筛选分箱的条件**

    # 线程数
    p=4
    # 任务数
    j=3
    # 完整度和污染率(50, 10, Bowers NBT 2017)
    c=50
    x=10

并行需要样本列表，请提前编写metadata.txt保存于result中

    # 快速读取文件生成样本ID列表再继续编写
    ls temp/qc/ | grep _1 | cut -f 1 -d '_' | sort -u | sed '1 i SampleID' > result/metadata.txt
    # 预览
    cat result/metadata.txt
    
### megahit组装Assemble

单样本并行组装，13m，314m

    /bin/rm -rf temp/megahit_*
    tail -n+2 result/metadata.txt|cut -f1|rush -j ${j} \
    "metawrap assembly -m 100 -t ${p} --megahit \
        -1 temp/qc/{}_1.fastq -2 temp/qc/{}_2.fastq \
        -o temp/megahit_{} "

### 分箱binning

单样本并行分箱，192p, 15m (concoct会使用所有线程)

    tail -n+2 result/metadata.txt|cut -f1|rush -j ${j} \
      "metawrap binning \
        -o temp/binning_{} -t ${p} \
        -a temp/megahit_{}/final_assembly.fasta \
        --metabat2 --maxbin2 --concoct \
        temp/qc/{}_*.fastq" 
        #  > /dev/null 2>&1 

### 分箱提纯bin refinement

    tail -n+2 result/metadata.txt|cut -f1|rush -j ${j} \
      "metawrap bin_refinement \
      -o temp/bin_refinement_{} -t ${p} \
      -A temp/binning_{}/metabat2_bins/ \
      -B temp/binning_{}/maxbin2_bins/ \
      -C temp/binning_{}/concoct_bins/ \
      -c ${c} -x ${x} "

## 4.2 dRep去冗余种/株基因组集

    # 进入虚拟环境drep和工作目录
    source activate drep
    cd ${wd}

# # 所有分箱至同一目录All bins in one directory
# 
#     mkdir -p ~/CRC_bing/temp/drep_in
#     # 混合组装分箱链接和重命名
#     ln -s `pwd`~/CRC_bing/temp/reassemble_bins/reassembled_bins/bin.* ~/CRC_bing/temp/drep_in/
#     ls -l ~/CRC_bing/temp/drep_in/
#     rename 'bin' 'Mx_All' ~/CRC_bing/temp/drep_in/bin.*
#     ls ~/CRC_bing/temp/drep_in/Mx*
# 
#     # 单样品分箱链接和重命名
#     for i in `tail -n+2 result/metadata.txt|cut -f1`;do
#        ln -s `pwd`/temp/bin_refinement_${i}/metawrap_50_10_bins/bin.* temp/drep_in/
#        rename "bin" "Sg_${i}" temp/drep_in/bin.*
#     done
#     # 删除空白中无效链接
#     rm -f temp/drep_in/*\*
#     # 统计混合和单样本来源数据，10个混，5个单；不同系统结果略有差异
#     ls temp/drep_in/|cut -f 1 -d '_'|uniq -c
#     # 统计混合批次/单样本来源
#     ls temp/drep_in/|cut -f 2 -d '_'|cut -f 1 -d '.' |uniq -c
# 
# 按种水平去冗余：40min，15个为10个，8个来自混拼，2个来自单拼

    mkdir -p /home/hlli/AUC/temp/drep95
    rm -rf temp/drep95/data/checkM
    time dRep dereplicate /home/hlli/AUC/temp/drep95/ \
      -g /home/hlli/AUC/temp/reassembled_bins/*.fa  \
      -sa 0.95 -nc 0.30 -comp 50 -con 10 -p 40 &
    # 运行时如果报错，加-d参数，在temp/drep95/log/cmd_logs中查看日志

# (可选)按株水平99%去冗余，20-30min

    mkdir -p temp/drep95
    dRep dereplicate temp/drep95/ \
      -g temp/drep_in/*.fa \
      -sa 0.99 -nc 0.30 -comp 50 -con 10 -p 5
    ls -l temp/drep95/dereplicated_genomes/ | grep '.fa' | wc -l
    

主要结果temp/drep95中：

*   非冗余基因组集：temp/drep95/dereplicated\_genomes/\*.fa
*   聚类信息表：temp/drep95/data\_tables/Cdb.csv
*   聚类和质量图：temp/drep95/figures/\*clustering\*

## 4.3 GTDB-tk物种注释和进化树

# 启动软件所在虚拟环境

    source activate gtdbtk
    
    # export GTDBTK_DATA_PATH="~db/gtdb"
    gtdbtk -v # 2.3.2
    
# 细菌基因组物种注释

# 以上面鉴定的10个种为例，注意扩展名要与输入文件一致，可使用压缩格式gz。主要结果文件描述：此9个细菌基因组，结果位于tax.bac120开头的文件，如物种注释 tax.bac120.summary.tsv。古菌结果位于tax.ar53开头的文件中。

    cd ${wd}/binning
     mkdir -p ~/PRJNA762199/temp/gtdb_classify
     # 一定要设置这样一步，将你下载的参考数据库放在指定路径并加入GTDBTK_DATA_PATH
    export GTDBTK_DATA_PATH="/home/hlli/db/gtdb/release207_v2/"
    # 10个基因组，24p，100min 152 G内存
    time gtdbtk classify_wf \
        --genome_dir ~/PRJNA762199/temp/reassemble_bins/reassembled_bins \
        --out_dir ~/PRJNA762199/temp/gtdb_classify \
        --extension fa --skip_ani_screen \
        --prefix tax \
        --cpus 30 &
    # less -S按行查看，按q退出
    # less -S temp/gtdb_classify/tax.bac120.summary.tsv
    head ~/CRC_bing/temp/gtdb_classify/tax.bac120.summary.tsv
    head ~/CRC_bing/temp/gtdb_classify/tax.ar53.summary.tsv
    # CoverM可用于快速计算宏基因组中基因组bins丰度，
# 其效率和便捷度以及准确性都要高于metaWrap。(优先考虑coverM)
 #CoverM官网网站如下https://github.com/wwood/CoverM,官网上有具体的安装教程和使用方法，
 #可自行学习。
#Conda一键安装/或创建环境
    source activate coverm
 
 time coverm genome -d ~/PRJNA762199/temp/reassemble_bins/reassembled_bins/ \
-x fa -t 30 -c /home/hlli/PRJNA762199/seq_binning/*.fastq.gz > ~/PRJNA762199/temp/reassembled_bins_otu/all_bins_coverm.out &

    
# 多序列对齐结果建树

    # 以9个细菌基因组的120个单拷贝基因建树，1s
    mkdir -p ~/PRJNA762199/temp/gtdb_infer
    time gtdbtk infer --msa_file ~/PRJNA762199/temp/gtdb_classify/align/tax.bac120.user_msa.fasta.gz \
        --out_dir ~/PRJNA762199/temp/gtdb_infer --prefix tax --cpus 30 &

# 树文件`tax.unrooted.tree`可使用iTOL在线美化，也可使用GraphLan本地美化。

# 制作树注释文件：以gtdb-tk物种注释(tax.bac120.summary.tsv)和drep基因组评估(Widb.csv)信息为注释信息

    mkdir -p ~/PRJNA762199/result/itol
    # 制作分类学表
    tail -n+2 ~/CRC_bing/temp/gtdb_classify/tax.bac120.summary.tsv|cut -f 1-2|sed 's/;/\t/g'|sed '1 s/^/ID\tDomain\tPhylum\tClass\tOrder\tFamily\tGenus\tSpecies\n/' \
      > ~/CRC_bing/result/itol/tax.txt
    head ~/CRC_bing/result/itol/tax.txt
    # 基因组评估信息
    sed 's/,/\t/g;s/.fa//' temp/drep95/data_tables/Widb.csv|cut -f 1-7,11|sed '1 s/genome/ID/' \
      > result/itol/genome.txt
    head result/itol/genome.txt
    # 整合注释文件
    awk 'BEGIN{OFS=FS="\t"} NR==FNR{a[$1]=$0} NR>FNR{print $0,a[$1]}' result/itol/genome.txt result/itol/tax.txt|cut -f 1-8,10- > result/itol/annotation.txt
    head result/itol/annotation.txt
    
    # 进行注释的可视化
    cd ../binning/result/itol/
    ## 方案1. 分类彩带、数值热图、种标签
    # -a 找不到输入列将终止运行（默认不执行）-c 将整数列转换为factor或具有小数点的数字，-t 偏离提示标签时转换ID列，-w 颜色带，区域宽度等， -D输出目录，-i OTU列名，-l 种标签替换ID
    Rscript /home/hlli/code/table2itol.R -a -c double -D ~/AUC/result/itol/plan1 -i ID -l Species -t %s -w 0.5 ~/AUC/result/itol/annotation.txt
    # 生成注释文件中每列为单独一个文件

    ## 方案2. 数值柱形图，树门背景色，属标签
    Rscript /home/hlli/code/table2itol.R -a -d -c none -D ~/AUC/result/itol/plan2 -b Phylum -i ID -l Genus -t %s -w 0.5 ~/AUC/result/itol/annotation.txt

    ## 方案3.分类彩带、整数为柱、小数为热图
    Rscript /home/hlli/code/table2itol.R -c keep -D ~/AUC/result/itol/plan3 -i ID -t %s ~/AUC/result/itol/annotation.txt

    ## 方案4. 将整数转化成因子生成注释文件
    Rscript /home/hlli/code/table2itol.R -a -c factor -D ~/AUC/result/itol/plan4 -i ID -l Genus -t %s -w 0 ~/AUC/result/itol/annotation.txt
