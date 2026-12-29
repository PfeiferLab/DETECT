#~/.conda/envs/snakemake/bin/python
# Made by Mark
import argparse
import sys
import os
import json
import numpy as np

parser = argparse.ArgumentParser(description="Creates a config file, which is then passed to the DETECT workflow")
required_args = parser.add_argument_group('Required arguments')
required_args.add_argument("-C","--coverages",dest="coverages",help="Comma delimited string with coverages of Dam,Sire,Offspring in empirical data",required = True)
required_args.add_argument("-O","--output-directory",dest="output_directory",help="Output directory where all iteration outputs will be put. They will have the structure DETECT_output.${iteration}.txt.", required = True)
required_args.add_argument("-R","--reference-genome",dest="ref",help="Reference Genome of organism in question", required = True)
required_args.add_argument("-V","--input-variants",dest="input_variants",help="Variant catalog to act as false positives.",default="NONE",required = True)
optional_args = parser.add_argument_group('Optional arguments')
optional_args.add_argument("-KV","--known-variants",dest="known_variants",help="Variant catalog to be used during BQSR. If not specified, -V will be used.",default="NONE",required=False)
optional_args.add_argument("-U","--mutation-input",dest="mutation_input",help="Can either be a mutation rate if <1, can be a number of mutations to population if >=1, or can be a VCF containing specific mutations you wish to populate. Default: 0", default=0, required = False)
optional_args.add_argument("-CL","--contig-list",dest="chrom_list",help="List of contigs you want DNMs to be detected on, one per line. Default: All contigs.",default="ALL",required=False)
optional_args.add_argument("-FL","--fragment-length",dest="frag_len",help="Fragment lengths of empirical dataset. Default: 300",default=300,required=False)
optional_args.add_argument("-RL","--read-length", dest="read_length",help="Read lengths of empirical dataset. Default: 100",default=100,required=False)
optional_args.add_argument("-P","--pedigree",dest="pedigree",help="Comma delimited string with names of Dam,Sire,Offspring in VCF. If not specified, a child will be formed from two random individuals in the VCF. Default: \"None\"",required=False)
optional_args.add_argument("-SD","--frag-stdv",dest="frag_stdv",help="Fragment length standard deviation. Deafult: 30",default=30,required=False)
optional_args.add_argument("--trio",action="store_true",help="Specifies if the input VCF is trio variation data. Either --trio or --population required if -V is specified. Default: None",required = False)
optional_args.add_argument("--population",action="store_true",help="Specifies if the input VCF is population variation data. Either --trio or --population required if -V is specified. Default: None",required = False)
optional_args.add_argument("-WD","--working-directory",dest="working_directory",help="working directory in which to produce files. WARNING, depending on the coverage and size of genome, this workflow may take up significant space.",required=True)
optional_args.add_argument("--cpus",dest="cpu_count",help="The max number of CPUs you would like to use per job in the workflow. Default: 1",default=1,required=False)
optional_args.add_argument("--num-iterations",dest="num_iterations",help="The number of iterations you would like this to run, to get an idea of the distribution of recommended filters.",default=1,required=False)

args = parser.parse_args()

#Set argparse Variables
cwd = os.path.abspath(os.path.dirname(__file__))
ref = os.path.abspath(args.ref) 
mutation_input =  args.mutation_input
input_variants = os.path.abspath(args.input_variants)
known_variants = os.path.abspath(args.known_variants)
read_length = args.read_length
read_fragment = args.frag_len
frag_stdv = args.frag_stdv
output_directory = os.path.abspath(args.output_directory)
coverages = args.coverages 
pedigree = args.pedigree
chrom_list = os.path.abspath(args.chrom_list)
num_iterations=args.num_iterations
working_directory = os.path.abspath(args.working_directory)

output={}

#Create Working Directory if not already created
if not os.path.exists(working_directory):
    os.system("mkdir "+working_directory)

#Adding --num-iterations
output['num_iterations'] = num_iterations

# Adding -WD
output["working_directory"] = working_directory

#Adding -R
output["reference_genome"] = ref

#Check type of mutation input
if args.mutation_input == 0:
    sys.exit("ERROR: Mutation Rate not specified.")

try:
   mutation_input = float(mutation_input)
   if mutation_input >= 1:
       print("Mutation Count Detected.")
       mutation_input_type="count"
   else:
       print("Mutation Rate Detected.")
       mutation_input_type="rate"
except:
    print("Mutation File Detected.")
    mutation_input_type="file"

output['mutation_input'] = args.mutation_input
output['mutation_input_type'] = mutation_input_type

#Adding -RL
output["read_length"] = read_length

#Adding -RF
output["read_fragment"] = read_fragment

#Adding -SD
output["frag_stdv"] = frag_stdv

#Adding -O 
output["outdir"] = output_directory

#Check if input_variants exist, otherwise through error
if not os.path.exists(input_variants) and  args.input_variants != "NONE":
    sys.exit("ERROR: Input Variant File does not exist!")
if ref.endswith('.fa'):
    dict_file = ref.replace(".fa",".dict")
elif ref.endswith('.fna'):
    dict_file = dict_file.replace(".fna",".dict")
elif ref.endswith('.fasta'):
    dict_file = dict_file.replace(".fasta",".dict")
else:
    sys.exit("ERROR: reference genome does not end in .fa,.fna,or .fasta.")
try:
    open_dict_file = open(dict_file,'r')
except:
    sys.exit("ERROR: No dictionary detected. Please rerun this command after creating the dictionary.")

#Pull from dict file for chrom names/lengths                                    
#Adding "chroms"
chroms = []
if chrom_list != "ALL":
    chrom_list = os.path.abspath(args.chrom_list)
    chrom_list = open(chrom_list,'r')
    for line in chrom_list:
        chroms.append(line.strip())
output["chroms"] = {}
for line in open_dict_file:
    if len(line.split()) > 2:
        fields = line.strip().split()
        chrom_name = fields[1].split(":")[1]
        chrom_length = fields[2].split(":")[1]
        if chrom_list != "ALL":
            if chrom_name in chroms:
                output["chroms"][chrom_name] = chrom_length
        else:
            output["chroms"][chrom_name] = chrom_length
if len(output["chroms"].keys()) == 0:
    sys.exit("ERROR: No Chromosomes were added. This means your chromosome list does not match any of the chromosomes in your dictionary file.")

if input_variants.endswith('.gz'):
    vcf_idx = input_variants.replace(".vcf.gz",".vcf.gz.tbi")
else:
    vcf_idx = input_variants.replace(".vcf",".vcf.idx")


try:
    open_vcf_idx = open(vcf_idx,'r')
except:
    sys.exit("ERROR: No index for input VCF detected. Please rerun this command after indexing you input VCF with gatk IndexFeatureFile.")

#Adding -P
output["names"] = {}
if pedigree is not None:
    print("Parents detected")
    pedigree = pedigree.strip().split(",")
    output["names"]["parent_1"] = pedigree[0]
    output["names"]["parent_2"] = pedigree[1]
else:
    print("No parents detected. Randomly sampling...")
    for line in open(input_variants):
        if "CHROM" in line:
            samples = line.strip().split()[9:]
            break
    pedigree = np.random.choice(samples,2,replace=False)
    print("parents chosen:"+str(pedigree))
output["names"]["parent_1"] = pedigree[0]
output["names"]["parent_2"] = pedigree[1]

if len(pedigree) == 3:
    print("full trio detected, child is marked as final name in pedigree")
    output["names"]["child"] = pedigree[2]
else:
    print("child not detected, so offspring name is combination of parent names")
    output["names"]["child"] = pedigree[0]+"_"+pedigree[1]+"_offspring"

#Adding -C                                                                      
coverages = coverages.strip().split(",")                                        
output["coverages"] = {}                                                        
output["coverages"]["parent_1"] = coverages[0]                                 
output["coverages"]["parent_2"] = coverages[1]                                 
output["coverages"]["child"] = coverages[2]

#Adding -V
output["input_variants"] = args.input_variants

#Adding -KV                                                                      
if args.known_variants != "NONE":
    output["known_variants"] = known_variants

#Setting Trio or Population Level VCF
if args.trio:
    output["trio"] = 1
if args.population:
    output["population"] = 1

if args.trio and (pedigree is None or len(pedigree) < 3):
    sys.exit("ERROR: --trio is marked AND pedigree is not made up of three members. Change to --population, or input a complete trio (\"sire,dam,offspring\")")

if args.trio and args.population:
    sys.exit("ERROR: VCF cannot be both a trio and a population!")

if not args.trio and not args.population and args.input_variants != "NONE":
    sys.exit("ERROR: You must specify whether the VCF is a trio or a population!")

output["num_cores"] = int(args.cpu_count)

output["snakemake_dir"] = cwd

os.makedirs(working_directory+"/config",exist_ok=True)
outfile = open(working_directory+"/config/config.json",'w')
outfile.write(json.dumps(output,indent=4))
    
print("Config file created in working directory "+working_directory+"/config/.")
