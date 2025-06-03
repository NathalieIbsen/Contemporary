from gwf import AnonymousTarget
import os


####

#RUNNING dectectRUNS 
def Run_PSMC(TEMP_PATH:str, samplename:str, ref_genome_fasta:str, bam:str, Results_PATH:str, p:str):
    """PSMC"""
    inputs={'ref_genome_fasta': ref_genome_fasta,
            'bam': bam}
    outputs={'psmc ': '{Results_PATH}{samplename}.psmc'.format(samplename=samplename, Results_PATH=Results_PATH)}
    options={
    'cores': 5,
    'memory': '32g',
    'walltime': '10:00:00' 
    }
    spec="""

    bcftools mpileup -Ou -q 20 -f {ref_genome_fasta} {bam} | bcftools call -c - | vcfutils.pl vcf2fq -d 7 -D 40 > {TEMP_PATH}{samplename}.fq
        #edited for bin size til 50 bp
    fq2psmcfa -q20 -s50 {TEMP_PATH}{samplename}.fq > {TEMP_PATH}{samplename}.psmcfa

    psmc -N25 -t15 -r5 -p "{p}" -o {Results_PATH}{samplename}_{p}.psmc {TEMP_PATH}{samplename}.psmcfa


    """.format(TEMP_PATH=TEMP_PATH, samplename=samplename, ref_genome_fasta=ref_genome_fasta, bam=bam, Results_PATH=Results_PATH, p=p)
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)