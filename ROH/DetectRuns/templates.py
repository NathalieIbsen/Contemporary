from gwf import AnonymousTarget
import os

#RUNNING dectectRUNS 
def Run_detectRuns_sliding(DIR: str, genotypeFilePath:str, mapFilePath:str, OUTPUT_PATH:str, species:str, maxGap:str, maxOppRun:str, minLengthBps:str):
    """Run_detectRuns_sliding, for the inpur parameteres"""
    inputs={'ped_file': genotypeFilePath,
            'map_file': mapFilePath}
    outputs={'RUNs': '{OUTPUT_PATH}{species}_slidingRuns_minlength{minLengthBps}_maxOppRun{maxOppRun}_maxGap{maxGap}.txt'.format(species=species, maxGap=maxGap, maxOppRun=maxOppRun, minLengthBps=minLengthBps,OUTPUT_PATH=OUTPUT_PATH)}
    options={
    'cores': 4,
    'memory': '50g',
    'walltime': '20:00:00' 
    }
    spec="""
    export DIR="{DIR}"

    export genotypeFilePath="{genotypeFilePath}"

    export mapFilePath="{mapFilePath}"

    export OUTPUT_PATH="{OUTPUT_PATH}"

    export species="{species}"

    export maxGap="{maxGap}"
    export maxOppRun="{maxOppRun}"
    export minLengthBps="{minLengthBps}"

    # Call the R script
    Rscript DetectRUNS_script.R

    """.format(DIR=DIR, genotypeFilePath=genotypeFilePath, mapFilePath=mapFilePath, OUTPUT_PATH=OUTPUT_PATH, species=species, maxGap=maxGap, maxOppRun=maxOppRun, minLengthBps=minLengthBps)
    return AnonymousTarget(inputs=inputs, outputs=outputs, options=options, spec=spec)
