from gwf import AnonymousTarget
import os

#PART 4
##Running GONE2 and currentNe2 on the full data set and region partitions.
## Assuming both panmixia and metapopulation models 


def Prep_VCFS(VCFJutlandic: str, VCFSealandic: str, VCFSpp: str, name:str, 
                Temp_dir: str, QC_Dir: str):
    """Filtering the VCFs (species-wide, jutlandic and sealandic) for GONE2 and currentNe2 input."""
    inputs={'VCF': VCFSpp
            }
    outputs={'Filtered_VCF': '{Temp_dir}{name}_Spp_biallic_filtered.vcf'.format(Temp_dir=Temp_dir, name=name),
             'Filtered_VCF.gz': '{Temp_dir}{name}_Spp_biallic_filtered.vcf.gz'.format(Temp_dir=Temp_dir, name=name),
             'Jutlandic_filtered_VCF': '{Temp_dir}{name}_Jutlandic_biallic_filtered.vcf'.format(Temp_dir=Temp_dir, name=name),
             'Sealandic_filtered_VCF': '{Temp_dir}{name}_Sealandic_biallic_filtered.vcf'.format(Temp_dir=Temp_dir, name=name),
             'Spp_chr_list.txt': '{QC_Dir}{name}_Spp_chr_list.txt'.format(QC_Dir=QC_Dir, name=name),
             'Jutlandic_chr_list.txt': '{QC_Dir}{name}_Jutlandic_chr_list.txt'.format(QC_Dir=QC_Dir, name=name),
             'Sealandic_chr_list.txt': '{QC_Dir}{name}_Sealandic_chr_list.txt'.format(QC_Dir=QC_Dir, name=name)
             }
    options={
    'cores': 2,
    'memory': '12g',
    'walltime': '12:00:00'
    }
    spec = """

 #For the jutlandic VCF 
    #remove monomorphic sites
    bcftools view -v snps -m2 -M2 {VCFJutlandic} \
    | bcftools view -e 'AC==0 || AC==AN || MAC==1' \
    -o {Temp_dir}{name}_Jutlandic_biallic_filtered.vcf

    
    total_sites=$(bcftools view -H  {VCFJutlandic} | wc -l)
    total_snps=$(bcftools view -v snps {VCFJutlandic} | wc -l)
    biallelic_sites=$(bcftools view -H {Temp_dir}{name}_Jutlandic_biallic_filtered.vcf | wc -l)
    biallelic_snps=$(bcftools view -v snps {Temp_dir}{name}_Jutlandic_biallic_filtered.vcf | wc -l)
    

    echo "no. of sites in OG Jutland vcf: $total_sites" > {QC_Dir}snp_count_{name}.txt
    echo "no. of snps in OG Jutland vcf: $total_snps" >> {QC_Dir}snp_count_{name}.txt
    echo "no. of sites in Jutland post filter: $biallelic_sites" >> {QC_Dir}snp_count_{name}.txt
    echo "no. snps in Jutland post filter: $biallelic_snps" >> {QC_Dir}snp_count_{name}.txt
    echo "POST filter SHOULD HAVE ! $biallelic_snps SNPs = $biallelic_sites Sites!!" >> {QC_Dir}snp_count_{name}.txt

        echo "Jutland done filtering"

 #For the sealandic VCF 
    #remove monomorphic sites
    bcftools view -v snps -m2 -M2 {VCFSealandic} \
    | bcftools view -e 'AC==0 || AC==AN || MAC==1' \
    -o {Temp_dir}{name}_Sealandic_biallic_filtered.vcf

    
    total_sites=$(bcftools view -H  {VCFSealandic} | wc -l)
    total_snps=$(bcftools view -v snps {VCFSealandic} | wc -l)
    biallelic_sites=$(bcftools view -H {Temp_dir}{name}_Sealandic_biallic_filtered.vcf | wc -l)
    biallelic_snps=$(bcftools view -v snps {Temp_dir}{name}_Sealandic_biallic_filtered.vcf | wc -l)


    echo "no. of sites in OG Sealand vcf: $total_sites" >> {QC_Dir}snp_count_{name}.txt
    echo "no. of snps in OG Sealand vcf: $total_snps" >> {QC_Dir}snp_count_{name}.txt
    echo "no. of sites in Sealand post filter: $biallelic_sites" >> {QC_Dir}snp_count_{name}.txt
    echo "no. snps in Sealand post filter: $biallelic_snps" >> {QC_Dir}snp_count_{name}.txt
    echo "POST filter SHOULD HAVE ! $biallelic_snps SNPs = $biallelic_sites Sites!!" >> {QC_Dir}snp_count_{name}.txt

        echo "Sealand done filtering"

  #For species vcf
    #remove monomorphic sites
    bcftools view -v snps -m2 -M2 {VCFSpp} \
    | bcftools view -e 'AC==0 || AC==AN || MAC==1' \
    -o {Temp_dir}{name}_Spp_biallic_filtered.vcf

    total_sites=$(bcftools view -H  {VCFSpp} | wc -l)
    total_snps=$(bcftools view -v snps {VCFSpp} | wc -l)
    biallelic_sites=$(bcftools view -H {Temp_dir}{name}_Spp_biallic_filtered.vcf | wc -l)
    biallelic_snps=$(bcftools view -v snps {Temp_dir}{name}_Spp_biallic_filtered.vcf | wc -l)


    echo "no. of sites in OG Spp vcf: $total_sites" >> {QC_Dir}snp_count_{name}.txt
    echo "no. of snps in OG Spp vcf: $total_snps" >> {QC_Dir}snp_count_{name}.txt
    echo "no. of sites in Spp post filter: $total_snps" >> {QC_Dir}snp_count_{name}.txt
    echo "no. snps in Spp post filter: $biallelic_snps" >> {QC_Dir}snp_count_{name}.txt
    echo "POST filter SHOULD HAVE ! $biallelic_snps SNPs = $biallelic_sites Sites!!" >> {QC_Dir}snp_count_{name}.txt
    echo "Obs MAC==1 removes singleton alleles, but if a site had two alternative alleles and only one is singleton, one allele remains. This can slightly shift counts." >> {QC_Dir}snp_count_{name}.txt

    echo "Species file done filtering"
        
    #zip and index
    bgzip -c {Temp_dir}{name}_Jutlandic_biallic_filtered.vcf > {Temp_dir}{name}_Jutlandic_biallic_filtered.vcf.gz
    bcftools index --tbi {Temp_dir}{name}_Jutlandic_biallic_filtered.vcf.gz
    
    bgzip -c {Temp_dir}{name}_Sealandic_biallic_filtered.vcf > {Temp_dir}{name}_Sealandic_biallic_filtered.vcf.gz
    bcftools index --tbi {Temp_dir}{name}_Sealandic_biallic_filtered.vcf.gz

    bgzip -c {Temp_dir}{name}_Spp_biallic_filtered.vcf > {Temp_dir}{name}_Spp_biallic_filtered.vcf.gz
    bcftools index --tbi {Temp_dir}{name}_Spp_biallic_filtered.vcf.gz
    
    #Create chromosome list files
    tabix -l {Temp_dir}{name}_Jutlandic_biallic_filtered.vcf.gz > {QC_Dir}{name}_Jutlandic_chr_list.txt
    tabix -l {Temp_dir}{name}_Sealandic_biallic_filtered.vcf.gz > {QC_Dir}{name}_Sealandic_chr_list.txt
    tabix -l {Temp_dir}{name}_Spp_biallic_filtered.vcf.gz > {QC_Dir}{name}_Spp_chr_list.txt
    
    """.format(VCFSpp=VCFSpp, VCFJutlandic=VCFJutlandic,VCFSealandic=VCFSealandic,
               QC_Dir=QC_Dir, Temp_dir=Temp_dir, name=name)
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)



def Run_GONE2_panmixa(name:str, VCF: str, Output_Dir: str, CMMB: float):
    """Running GONE2 under panmixia model."""
    inputs={'VCF': VCF
            }
    outputs={'Ne': '{Output_Dir}/{name}_cmmb{CMMB}_GONE2_panmixia_Full_GONE2_Ne'.format(Output_Dir=Output_Dir, name=name, CMMB=CMMB)
             }
    options={
    'cores': 10,
    'memory': '12g',
    'walltime': '10:00:00' 
    }
    spec = """
    gone2 -t 10 -r {CMMB} {VCF} -o \
    {Output_Dir}/{name}_cmmb{CMMB}_GONE2_panmixia_Full

    """.format(VCF=VCF, CMMB=CMMB, Output_Dir=Output_Dir, name=name)
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)



def Run_GONE2_panmixa_chr(name:str, VCF: str, Output_Dir: str, CMMB: float):
    """Running GONE2 pr. Chromosome under panmixia model."""
    inputs={'VCF': VCF
            }
    outputs={'done_flag': f'{Output_Dir}/{name}_cmmb{CMMB}_GONE2_panmixia_chr_done.flag'
             }
    options={
    'cores': 10,
    'memory': '12g',
    'walltime': '24:00:00' 
    }
    spec = """
    echo "Starting .. "
        # get chromosome names from VCF index
    CHR_LIST=$(tabix -l {VCF}.gz)

   echo "Chromosomes found:"
   echo "$CHR_LIST"
   
   for CHR in $CHR_LIST; do
    output_tag={Output_Dir}/{name}_cmmb{CMMB}_GONE2_panmixia_${{CHR}}
    output_file={Output_Dir}/{name}_cmmb{CMMB}_GONE2_panmixia_${{CHR}}_GONE2_Ne

    # Skip if output file already exists
    if [ -f "$output_file" ]; then
        echo "Output for chromosome ${{CHR}} already exists. Skipping..."
        continue
    fi

        echo "Running GONE2 on chromosome ${{CHR}}"
        
        TMP_VCF="/faststorage/project/EcoGenetics/people/Nathalie/1_Project/scripts/4part_scripts/temps/Version2_runs/Maniola_jurtina/VCF/{name}_cmmb{CMMB}_${{CHR}}_GONE2_panmixa.vcf"

        # create temporary file
        bcftools view {VCF}.gz --regions $CHR --output-type v -o "$TMP_VCF"

        gone2 -t 10 -r {CMMB} "$TMP_VCF" \
            -o $output_tag
        
        rm "$TMP_VCF"  # clean up
    done

    touch {Output_Dir}/{name}_cmmb{CMMB}_GONE2_panmixia_chr_done.flag

    """.format(VCF=VCF, CMMB=CMMB, Output_Dir=Output_Dir, name=name)
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)


def Run_GONE2_panmixa_Jack(name:str, VCF: str, Output_Dir: str, CMMB: float):
    """Running GONE2 under panmixia model. With sample jack-knife"""
    inputs={'VCF': VCF
            }
    outputs={'done_flag': f'{Output_Dir}/{name}_cmmb{CMMB}_GONE2_panmixia_Jack-knife_done.flag'
             }
    options={
    'cores': 10,
    'memory': '12g',
    'walltime': '24:00:00' 
    }
    spec = """
    echo "Starting .. "

    # Get sample names
    SAMPLE_LIST=$(bcftools query -l {VCF}.gz)

    echo "Samples found:"
    echo "$SAMPLE_LIST"

    for SAMPLE in $SAMPLE_LIST; do
        output_tag={Output_Dir}/{name}_cmmb{CMMB}_GONE2_panmixia_${{SAMPLE}}
        output_file={Output_Dir}/{name}_cmmb{CMMB}_GONE2_panmixia_${{SAMPLE}}_GONE2_Ne

        # Skip if output file already exists
        if [ -f "$output_file" ]; then
            echo "Output for sample $SAMPLE already exists. Skipping..."
            continue
        fi
        
        TMP_VCF="/faststorage/project/EcoGenetics/people/Nathalie/1_Project/scripts/4part_scripts/temps/Version2_runs/Maniola_jurtina/VCF/{name}_cmmb{CMMB}_${{SAMPLE}}_GONE2_panmixa.vcf"

        # create temporary file (Remove one sample subset)
        bcftools view -s ^${{SAMPLE}} {VCF}.gz -Ov -o "$TMP_VCF"

        gone2 -t 10 -r {CMMB} "$TMP_VCF" -o $output_tag
        rm "$TMP_VCF"  # clean up
    done

    touch {Output_Dir}/{name}_cmmb{CMMB}_GONE2_panmixia_Jack-knife_done.flag

    """.format(VCF=VCF, CMMB=CMMB, Output_Dir=Output_Dir, name=name)
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)


def Run_GONE2_Metapop(name:str, VCF: str, Output_Dir: str, CMMB: float):
    """Running GONE2 under Metapopualtion model."""
    inputs={'VCF': VCF
            }
    outputs={'Ne': f'{Output_Dir}/{name}_cmmb{CMMB}_GONE2_Metapop_Full_GONE2_Ne_mix'
             }
    options={
    'cores': 10,
    'memory': '12g',
    'walltime': '24:00:00' 
    }
    spec = """
    gone2 -t 10 -r {CMMB} -x {VCF} -o \
    {Output_Dir}/{name}_cmmb{CMMB}_GONE2_Metapop_Full
    
    """.format(VCF=VCF, CMMB=CMMB, name=name, Output_Dir=Output_Dir)
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)



def Run_GONE2_Metapop_Jack(name:str, VCF: str, Output_Dir: str, CMMB: float):
    """Running GONE2 under Metapop model."""
    inputs={'VCF': VCF
            }
    outputs={'done_flag': f'{Output_Dir}/{name}_GONE2_Metapop_Jack-knife_done.flag'
             }
    options={
    'cores': 10,
    'memory': '12g',
    'walltime': '24:00:00' 
    }
    spec = """
    
    echo "Starting .. "

    # Get sample names
    SAMPLE_LIST=$(bcftools query -l {VCF}.gz)

    echo "Samples found:"
    echo "$SAMPLE_LIST"

    for SAMPLE in $SAMPLE_LIST; do
        output_tag={Output_Dir}/{name}_cmmb{CMMB}_GONE2_Metapop_${{SAMPLE}}
        output_file="${{output_tag}}_GONE2_Ne_mix"

        # Skip if output file already exists
            if [ -f "$output_file" ]; then
        echo "Output for sample $SAMPLE already exists. Skipping..."
        continue
        fi
        echo "Running GONE2 for sample ${{SAMPLE}}"
        
        TMP_VCF="/faststorage/project/EcoGenetics/people/Nathalie/1_Project/scripts/4part_scripts/temps/Version2_runs/Maniola_jurtina/VCF/{name}_cmmb{CMMB}_${{SAMPLE}}_GONE2_metapop.vcf"

        # create temporary file (one sample subset)
        bcftools view -s ^${{SAMPLE}} {VCF}.gz -Ov -o "$TMP_VCF"

        gone2 -t 10 -r {CMMB} -x "$TMP_VCF" -o $output_tag

        rm "$TMP_VCF"  # clean up
    done

    touch {Output_Dir}/{name}_GONE2_Metapop_Jack-knife_done.flag

    """.format(VCF=VCF, CMMB=CMMB, Output_Dir=Output_Dir, name=name)
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)



def Run_CurrentNE2_panmixa(name:str, VCF: str, Output_Dir: str, CMMB: float):
    """Running CurrentNE2 under panmixia model."""
    inputs={'VCF': VCF
            }
    outputs={'Ne': f'{Output_Dir}/{name}_cmmb{CMMB}_CurrentNe_panmixia_Full'
             }
    options={
    'cores': 10,
    'memory': '12g',
    'walltime': '3-00:00:00' 
    }
    spec = """

    currentne2 -k 0 -t 10 -r {CMMB} {VCF} -o \
    {Output_Dir}/{name}_cmmb{CMMB}_CurrentNe_panmixia_Full

    """.format(VCF=VCF, CMMB=CMMB, name=name, Output_Dir=Output_Dir)
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)


def Run_CurrentNE2_panmixa_Jack(name:str, VCF: str, Output_Dir: str, CMMB: float):
    """Running CurrentNe under panmixia model. pr. CHR"""
    inputs={'VCF': VCF
            }
    outputs={'done_flag': f'{Output_Dir}/{name}_cmmb{CMMB}_CurrentNe_panmixia_Jack-knife_done.flag'
             }
    options={
    'cores': 10,
    'memory': '12g',
    'walltime': '3-00:00:00' 
    }
    spec = """
    echo "Starting .. "

    # Get sample names
    SAMPLE_LIST=$(bcftools query -l {VCF}.gz)

    echo "Samples found:"
    echo "$SAMPLE_LIST"

    for SAMPLE in $SAMPLE_LIST; do
        output_file={Output_Dir}/{name}_cmmb{CMMB}_CurrentNe2_panmixia_${{SAMPLE}}

        # Skip if output file already exists
        if [ -f "$output_file" ]; then
            echo "Output for sample $SAMPLE already exists. Skipping..."
            continue
        fi
    
        echo "Running GONE2 for sample ${{SAMPLE}}"
    
        TMP_VCF="/faststorage/project/EcoGenetics/people/Nathalie/1_Project/scripts/4part_scripts/temps/Version2_runs/Maniola_jurtina/VCF/{name}_cmmb{CMMB}_${{SAMPLE}}_CurrentNE2_panmixa.vcf"

        # create temporary file (one sample subset)
        bcftools view -s ^${{SAMPLE}} {VCF}.gz -Ov -o "$TMP_VCF"

        currentne2 -k 0 -t 10 -r {CMMB} "$TMP_VCF" -o $output_file

        rm "$TMP_VCF"  # clean up
    done

    touch {Output_Dir}/{name}_cmmb{CMMB}_CurrentNe_panmixia_Jack-knife_done.flag

    """.format(VCF=VCF, CMMB=CMMB, Output_Dir=Output_Dir, name=name)
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)


def Run_CurrentNE2_Metapop(name:str, VCF: str, Output_Dir: str, CMMB: float):
    """Running GONE2 under Metapopualtion model."""
    inputs={'VCF': VCF
            }
    outputs={'Ne': f'{Output_Dir}/{name}_cmmb{CMMB}_CurrentNe_Metapop_Full'
             }
    options={
    'cores': 10,
    'memory': '12g',
    'walltime': '3-00:00:00' 
    }
    spec = """
    currentne2 -t 10 -r {CMMB} -x {VCF} -o \
    {Output_Dir}/{name}_cmmb{CMMB}_CurrentNe_Metapop_Full
    """.format(VCF=VCF, CMMB=CMMB, name=name, Output_Dir=Output_Dir)
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)

def Run_CurrentNE2_Metapop_Jack(name:str, VCF: str, Output_Dir: str, CMMB: float):
    """Running CurrentNE2 under panmixia model. one run pr. chromosome"""
    inputs={'VCF': VCF
            }
    outputs={'done_flag': f'{Output_Dir}/{name}_cmmb{CMMB}_CurrentNe_Metapop_Jack-knife_done.flag'
             }
    options={
    'cores': 10,
    'memory': '12g',
    'walltime': '6-00:00:00' 
    }
    spec = """
    echo "Starting .. "

    # Get sample names
    SAMPLE_LIST=$(bcftools query -l {VCF}.gz)

    echo "Samples found:"
    echo "$SAMPLE_LIST"

    for SAMPLE in $SAMPLE_LIST; do
        output_file={Output_Dir}/{name}_cmmb{CMMB}_CurrentNe_Metapop_${{SAMPLE}}

        # Skip if output file already exists
        if [ -f "$output_file" ]; then
            echo "Output for sample $SAMPLE already exists. Skipping..."
            continue
        fi
        echo "Running GONE2 for sample ${{SAMPLE}}"
    
        TMP_VCF="/faststorage/project/EcoGenetics/people/Nathalie/1_Project/scripts/4part_scripts/temps/Version2_runs/Maniola_jurtina/VCF/{name}_cmmb{CMMB}_${{SAMPLE}}_CurrentNE2_metapop.vcf"

        # create temporary file (one sample subset)
        bcftools view -s ^${{SAMPLE}} {VCF}.gz -Ov -o "$TMP_VCF"

        currentne2 -t 10 -r {CMMB} -x "$TMP_VCF" -o $output_file

        rm "$TMP_VCF"  # clean up
    done

    touch {Output_Dir}/{name}_cmmb{CMMB}_CurrentNe_Metapop_Jack-knife_done.flag

    """.format(VCF=VCF, CMMB=CMMB, Output_Dir=Output_Dir, name=name)
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)