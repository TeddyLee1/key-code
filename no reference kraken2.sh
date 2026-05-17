# 安装kraken2.0软件过程较为复杂
# 创建一个新的虚拟环境，python=3.7
conda create -n kraken2 python=3.7
conda create -n new_kraken2 python=3.7
# 激活相应的环境
source activate kraken2
source activate new_kraken2
source activate metagenome_env
# 安装kraken2
conda install kraken2
conda update kraken2
conda install KrakenTools

pip install kraken2

# 更改脚本
find -name rsync_from_ncbi.pl 

# 把rsync_from_ncbi.pl文件的第46行的
# 
# “ if (! ($full_path =~ s#^ftp://${qm_server}${qm_server_path}/##)) ”
# 
# 换成
# 
# “if (! ($full_path =~ s#^https://${qm_server}${qm_server_path}/##))”
# 
# 具体操作如下：
# 
# （1）首先在服务器中定位rsync_from_ncbi.pl 文件的位置，使用find命令：

# 先把标记kraken2的文件夹下的rsync_from_ncbi.pl文件进行修改，将第46行的ftp改成https。
# kraken2依托的conda环境qc2的rsync_from_ncbi.pl 也需要修改，于是cd到~/miniconda3/envs/qc2/libexec 文件夹下，
# 将rsync_from_ncbi.pl按照同样的方式进行了修改。
# 下载数据库
# kraken2-build --standard --threads 30 --db ~/db/kraken2
#建立索引
kraken2-build --build --threads 35 --db ~/db/kraken2 &
mkdir -p temp/kraken2
# 单样本代码
time kraken2 --db ~/db/kraken2 --paired temp/qc/A-03_1_kneaddata_paired_1.fastq temp/qc/A-03_1_kneaddata_paired_2.fastq \
      --threads 15 --use-names --report-zero-counts \
      --report temp/kraken2/A-03.report \
      --output temp/kraken2/A-03.output &
# 集中批次处理代码    
time for i in `tail -n+2 metadata.txt | cut -f 1`;do \
kraken2 --db ~/db/kraken2 --paired temp/qc/${i}_1_kneaddata_paired_1.fastq temp/qc/${i}_1_kneaddata_paired_2.fastq \
      --threads 35 --use-names --report-zero-counts \
      --report temp/kraken2/${i}.report \
      --output temp/kraken2/${i}.output;done &
      
# 使用krakentools转换report为mpa格式

   time for i in `tail -n+2 metadata.txt|cut -f 1`;do \
      kreport2mpa.py -r temp/kraken2/${i}.report \
                     --display-header -o temp/kraken2/${i}.mpa; done &
# # 补充未转化的report
# kreport2mpa.py -r ~/AUC/temp/kraken2/ERR688641.report \
#         --display-header -o ~/AUC/temp/kraken2/ERR688641.mpa
# 
time for i in `tail -n+2 metadata.txt | cut -f 1`;do \
kraken2 --threads 35 \
  --db ~/db/kraken2 --paired ~/AUC/temp/qc/${i}_1_kneaddata_paired_1.fastq ~/AUC/temp/qc/${i}_1_kneaddata_paired_2.fastq \
  # --fastq-input --gzip-compressed /home/lijing/lijing202110/20211019test-data/NY_rawdata.fq.gz \
  --classified-out ~/AUC/temp/kraken2_clas/${i}output_classify \
  --unclassified-out ~/AUC/temp/kraken2_clas/${i}output_unclassify> ~/AUC/temp/kraken2_clas/${i}_raw.kraken;done &

# # 合并样本为表格

    mkdir -p result/kraken2
    # 输出结果行数相同，但不一定顺序一致，要重新排序
    tail -n+2 metadata.txt|cut -f1|rush -j 1 \
      'tail -n+2 temp/kraken2/{1}.mpa | LC_ALL=C sort | cut -f 2 | sed "1 s/^/{1}\n/" > temp/kraken2/{1}_count '
    # 提取第一样本品行名为表行名
    header=`tail -n 1 metadata.txt | cut -f 1`
    echo $header
    tail -n+2 temp/kraken2/${header}.mpa | LC_ALL=C sort | cut -f 1 | \
      sed "1 s/^/Taxonomy\n/" > temp/kraken2/0header_count
    head -n3 temp/kraken2/0header_count
    # paste合并样本为表格
    ls temp/kraken2/*count
    paste temp/kraken2/*count > result/kraken2/tax_count.mpa
    # 检查表格及统计
    csvtk -t stat result/kraken2/tax_count.mpa
    head -n 5 result/kraken2/tax_count.mpa
    
    ### Bracken丰度估计

# 参数简介：

# *   \-d为数据库，-i为输入kraken2报告文件
# *   r是读长，此处为100，通常为150，o输出重新估计的值
# *   l为分类级，可选域D、门P、纲C、目O、科F、属G、种S级别丰度估计
# *   t是阈值，默认为0，越大越可靠，但可用数据越少
# 
# 循环重新估计每个样品的丰度，请修改tax分别重新计算P和S各1次

    # 设置估算的分类级别D,P,C,O,F,G,S，常用门P和种S
    tax=P
    mkdir -p temp/bracken
  time for i in `tail -n+2 metadata.txt|cut -f1`;do
        bracken -d ~/db/kraken2/ \
          -i temp/kraken2/${i}.report \
          -r 150 -l ${tax} -t 0 \
          -o temp/bracken/${i}.brk \
          -w temp/bracken/${i}.report; done
          # i=C1
        # bracken -d ~/db/kraken2/ \
        #   -i ~/PRJNA762199/temp/kraken2/${i}.report \
        #   -r 100 -l ${tax} -t 0 \
        #   -o ~/PRJNA762199/temp/bracken/${i} \
        #   -w ~/PRJNA762199/temp/bracken/${i}.report; done
        #   
    # bracken结果合并成表
    # 输出结果行数相同，但不一定顺序一致，要按表头排序
     # 需要确认行数一致才能按以下方法合并      
    wc -l temp/bracken/*.report
    # 仅提取第6列reads count，并添加样本名
    tail -n+2 metadata.txt|cut -f1|rush -j 1 \
      'tail -n+2 temp/bracken/{1}.brk | LC_ALL=C sort | cut -f6 | sed "1 s/^/{1}\n/" > temp/bracken/{1}.count'
    # 提取第一样本品行名为表行名
    h=`tail -n1 metadata.txt|cut -f1`
    tail -n+2 temp/bracken/${h}.brk | LC_ALL=C sort | cut -f1 | \
      sed "1 s/^/Taxonomy\n/" > temp/bracken/0header.count
    # 检查文件数，为n+1
    ls temp/bracken/*count | wc
    # paste合并样本为表格，并删除非零行
    paste temp//bracken/*count > result/kraken2/bracken.${tax}.txt
    # 统计行列，默认去除表头
    csvtk -t stat result/kraken2/bracken.${tax}.txt
    # 按频率过滤，-r可标准化，-e过滤(microbiome_helper)
    Rscript ~/code/filter_feature_table.R \
      -i result/kraken2/bracken.${tax}.txt \
      -p 0.01 \
      -o result/kraken2/bracken.${tax}.0.01.txt
    csvtk -t stat result/kraken2/bracken.${tax}.0.01.txt



# 把物种注释表整理出来
python3 /home/hlli/code/make_taxonomy_from_bracken.py \
  bracken.S.txt \
  tax_count.mpa \
  taxonomy.txt \
  bracken.S.with_taxonomy.txt



# 个性化结果筛选

    # 门水平去除脊索动物(人)
    grep 'Chordata' ~/CHI/result/kraken2/bracken.G.0.01
    grep -v 'Chordata' ~/CHI/result/kraken2/bracken.G.0.01 > ~/CHI/result/kraken2/bracken.G.0.01-H

    # 按物种名手动去除宿主污染，以人为例(需按种水平计算相关结果)
    # 种水平去除人类P:Chordata,S:Homo sapiens
    grep 'Homo sapiens' ~/CHI/result/kraken2/bracken.S.0.01
    grep -v 'Homo sapiens' ~/CHI/result/kraken2/bracken.S.0.01 > ~/CHI/result/kraken2/bracken.S.0.01-H


# # beta多样性计算
#     
    beta_diversity.py -i ~/PRJNA762199/temp/bracken/*.brk --type bracken \
      > ~/PRJNA762199/result/kraken2/beta.txt
    cat ~/PRJNA762199/result/kraken2/beta.txt
    
    
# 分析后清理每条序列的注释大文件

    rm -rf ~/CHI/temp/kraken2/*.output   
    
    # 转换为metaphalan2 spf格式，分隔符为下划线“_”
    awk 'BEGIN{OFS=FS="\t"}{delete a; a["d"]="unclassified";a["p"]="unclassified";a["c"]="unclassified";a["o"]="unclassified";a["f"]="unclassified";a["g"]="unclassified";a["s"]="unclassified"; \
      split($1,x,"|");for(i in x){split(x[i],b,"_");a[b[1]]=b[2];} \
      print a["d"],a["p"],a["c"],a["o"],a["f"],a["g"],a["s"],$0;}' \
      ~/CHI/result/kraken2/tax_count.txt > ~/CHI/result/kraken2/temp.txt
    cut -f 1-7,10- ~/CHI/result/kraken2/temp.txt > ~/CHI/result/kraken2/tax_count.spf
    sed -i '1 s/unclassified\tunclassified\tunclassified\tunclassified\tunclassified\tunclassified\tunclassified/Domain\tPhylum\tClass\tOrder\tFamily\tGenus\tSpecies/' \
      ~/CHI/result/kraken2/tax_count.spf
# 绘制属水平Top30箱线图  
 Rscript ~/code/metaphlan_boxplot.R \
-i /home/hlli/PRJNA762199/result/kraken2/bracken.G.0.01.txt \
-t Taxonomy \
-n 30 \
-o ~/PRJNA762199/result/kraken2/boxplot_Genus

    
# 绘制门水平Top10箱线图
Rscript ~/code/metaphlan_boxplot.R \
-i ~/PRJNA762199/result/kraken2/bracken.P.0.01.txt \
-t Taxonomy \
-n 10 \
-o ~/PRJNA762199/result/kraken2/boxplot_Phylum


# 提取种级别、抽平、计算6种alpha多样性指数(如果计算的原始文件有NA，要先删除带有NA的列进行计算)
Rscript ~/code/kraken2alpha.R \
--input ~/PRJNA762199/result/kraken2/tax_count.mpa \
--depth 0 \
--species ~/PRJNA762199/result/kraken2/tax_count.mpa \
--normalize ~/PRJNA762199/result/kraken2/tax_count.norm \
--output ~/PRJNA762199/result/kraken2/tax_count.alpha

# 绘制箱线图,可选richness/chao1/shannon…
Rscript ~/code/alpha_boxplot.R \
-i ~/PRJNA762199/result/kraken2/tax_count.alpha \
-a invsimpson \
-d ~/PRJNA762199/metadata.txt \
-n group \
-o ~/PRJNA762199/result/kraken2/ \
-w 89 -e 59

# 多样性计算需要抽平并计算beta多样性，-d指定最小样本量，默认0
# 为最小值，抽平文件tax_count.norm/bracken.S.norm，alpha多样性bracken.S.alpha
# 服务器使用usearch应在官网下载linux版本放在环境变量下，即可使用
#  Beta多样性距离矩阵计算
usearch -beta_div ~/PRJNA762199/result/kraken2/tax_count.norm \
-filename_prefix ~/PRJNA762199/result/kraken2/beta/

# Beta多样性可选距离有 bray_curtis, euclidean, jaccard, manhattan
dis=manhattan
Rscript ~/code/beta_pcoa.R \
--input ~/PRJNA762199/result/kraken2/beta/${dis}.txt \
--design ~/PRJNA762199/metadata.txt \
--group group \
--width 89 --height 59 \
--output ~/PRJNA762199/result/kraken2/beta/pcoa.${dis}.pdf
# 以门(P)/种(S)水平为例，结果包括output.sample/group.pdf两个文件
tax=S
Rscript ~/code/tax_stackplot.R \
--input ~/PRJNA762199/result/kraken2/bracken.${tax}.txt --design ~/PRJNA762199/metadata.txt \
--group group --output ~/PRJNA762199/result/kraken2/bracken.${tax}.stackplot \
--legend 8 --width 178 --height 118

# Krona图
time for i in `tail -n+2 ~/PRJNA762199/metadata.txt|cut -f1`;do
        kreport2krona.py -r ~/PRJNA762199/temp/bracken/${i}.report -o ~/PRJNA762199/temp/bracken/${i}.krona --no-intermediate-ranks
        ktImportText ~/PRJNA762199/temp/bracken/${i}.krona \
        -o ~/PRJNA762199/result/krona/krona.${i}.html;done