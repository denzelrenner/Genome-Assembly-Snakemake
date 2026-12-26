import os
# rule get_hifi:
#     output:
#         fastq="{sample}/s1_get_input_data/HiFi/{sample}.fastq.gz"
#     conda:
#         "../../envs/mapping-tools.yml"
#     threads:
#         8
#     resources:
#         runtime=240,
#         mem_mb=5000,
#     params:
#         hifi=lambda w: sampleInfo[w.sample]['HiFi'],
#         operation=lambda w: sampleInfo[w.sample]['hifi_operation'],
#     shell:
#         '''
#         export PATH=$CONDA_PREFIX/bin:$PATH

#         if [ {params.operation} = 'convert' ];then

#             samtools fastq --threads {threads} {params.hifi} | pigz -p {threads} -6 > {output.fastq}

#         elif [ {params.operation} = 'compress' ];then

#             piqz -p {threads} -6 -c {params.hifi} > {output.fastq}

#         elif [ {params.operation} = 'copy' ];then

#             ln -s {params.hifi} {output.fastq}

#         fi
#         '''        
rule get_hifi:
    output:
        fastq="{sample}/s1_get_input_data/HiFi/{sample}.fastq.gz"
    conda:
        "../../envs/hifiadapterfilt.yml"
    threads:
        16
    resources:
        runtime=480,
        mem_mb=10000,
    params:
        hifi=lambda w: sampleInfo[w.sample]['HiFi'],
        hifiadapterfiltDB=config['hifiadapterfiltDB_path'],
        operation=lambda w: sampleInfo[w.sample]['hifi_operation'],
    shell:
        '''
        export PATH=$PATH:$CONDA_PREFIX/bin        
        export PATH=$PATH:{params.hifiadapterfiltDB}

	
        # move into outdir
        cd {wildcards.sample}/s1_get_input_data/HiFi

        # get base filename symlink
        hifiFile=$(basename {params.hifi})

        # create symlink to file
        ln -s {params.hifi} ./

        # run filter script
        hifiadapterfilt.sh \
            -p {wildcards.sample} \
            -l 44 \
            -m 97 \
            -t {threads} \
            -o ./

        # remove symlink 
        rm $hifiFile
        
        # change name 
        mv {wildcards.sample}/s1_get_input_data/HiFi/*.filt.fastq.gz {output.fastq}
        '''
