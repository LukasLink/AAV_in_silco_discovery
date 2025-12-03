import math
import numpy as np
import pandas as pd
import re #for extracting strings in brackets
from pathlib import Path
import os
import glob
import argparse
from collections import Counter
from Bio.Seq import Seq

def dir_path(string):
    '''Function to check if the input is actually an existing directory'''
    if os.path.isdir(string):
        return string
    else:
        raise NotADirectoryError(string)


#Define The Argparser
parser = argparse.ArgumentParser()
parser.add_argument("-i", "--input", 
                    action ="store",
                    type=dir_path ,
                    required=True, 
                    help="Input master Directory also reffered to as BamDir")
parser.add_argument("-t", "--test", 
                    action ="store_true",
                    help="Run the Programm in test mode, only going through the first 3 itterations",
                    required=False)
parser.add_argument("-s", "--silent", 
                    action ="store_true",
                    required=False, 
                    help="The Programm will make no outputs to the console.")
args = parser.parse_args()


def find_Rep_Cap (sequence):
    '''
    The Rep and Cap positions start with 0 not with 1 !!!!
    for actual positions 1 needs to be added.
    '''
    length_list = []
    start_stop_tupel = []
    dna = sequence
    frames = [] # storing the six frame translation that it zould be extacted from the fragments 

    # create the positive frames
    # split the frames into codons for better performance
    frames.append([dna[i:i + 3] for i in range(0, len(dna), 3)])
    frames.append([dna[i:i + 3] for i in range(1, len(dna), 3)])
    frames.append([dna[i:i + 3] for i in range(2, len(dna), 3)])
    '''
    #### Uncomment this part to look for ORFs on the reverse strand. 
    # reverse compliment of the fragment
    reverse = {"A": "T", "C": "G", "T": "A", "G": "C"}
    for i in range(len(dna)):
        reverseCdna.append(reverse[dna[-i - 1]]) if dna[-i - 1] in reverse.keys() else reverseCdna.append(dna[-i - 1])  # if any contamination found we keep it for further more check
    reverseCdna = ''.join(reverseCdna) # joining 
    # create the negative frames
    frames.append([reverseCdna[i:i + 3] for i in range(0, len(reverseCdna), 3)])
    frames.append([reverseCdna[i:i + 3] for i in range(1, len(reverseCdna), 3)])
    frames.append([reverseCdna[i:i + 3] for i in range(2, len(reverseCdna), 3)])
    '''

    for i in range(0,len(frames),1): #looping all the frames
        start=0
        while start <len(frames[i]): #looping each frame for start and stop codons 
            if frames[i][start]=="ATG" : #or frames[i][start]=="TTG" or frames[i][start]=="CTG" or frames[i][start]=="GTG" 
                for stop in range(start+1,len(frames[i]),1):
                     if frames[i][stop]=="TAA" or  frames[i][stop]=="TAG" or  frames[i][stop]=="TGA" :
                        start_pos = start*3+i
                        stop_pos = stop*3+i+2
                        length = stop_pos - start_pos
                        start_stop_tupel.append((start_pos,stop_pos))
                        length_list.append(length)
                        start = stop+1 # avoiding multiple start codons
                        break
                            
                         
            start+=1
   
    max_length = 0
    max_length_2 = 0
    max_tup = (0,0)
    for length, tupel in zip(length_list,start_stop_tupel):
        
        if length > max_length_2:
            if length > max_length:
                max_tup_2 = max_tup
                max_length_2 = max_length
                max_tup = tupel
                max_length = length
            else:
                max_tup_2 = tupel
                max_length_2 = length
                
    if max_tup_2[0] < max_tup[0]:
        Rep = (max_tup_2[0],max_tup_2[1],max_length_2)
        Cap = (max_tup[0],max_tup[1],max_length)
    else:
        Cap = (max_tup_2[0],max_tup_2[1],max_length_2)
        Rep = (max_tup[0],max_tup[1],max_length)
        
    return (Rep,Cap)
    
        
        
def get_N_percentage (sequence):
    N_counter = 0
    for char in sequence:
        if char == "N":
            N_counter += 1
    N_percent = N_counter/len(sequence)*100
    return (N_counter,N_percent)

def get_N_Cap_percentage (sequence,start,end):
    N_counter = 0
    for index in range(len(sequence)):
        char = sequence[index]
        if index < start or index > end:
            continue
        if char == "N":
            N_counter += 1
    N_percent = N_counter/len(sequence)*100
    return (N_counter,N_percent)

def analyze_quality (quality_list):
    quality_list = [float(x) for x in quality_list]
    max_qual = max(quality_list)
    min_qual = min(quality_list)
    mean_qual = np.mean(quality_list)
    std_qual = np.std(quality_list)
    qual_0_counter = 0
    for quality in quality_list:
        if quality == 0 or quality == None:
            qual_0_counter += 1
            
    return (min_qual,max_qual,mean_qual,std_qual,qual_0_counter)

def read_VCF_file_to_lines(file_path):    
      
    with open(file_path, 'r') as file:

        lines = file.readlines()        
            
    return lines

def find_duplicate_indices(sequence,item):
    start_at = -1
    location_list = []
    while True:
        try:
            location = sequence.index(item,start_at+1)
        except ValueError:
            break
        else:
            location_list.append(location)
            start_at = location
    return location_list

def extend_list_in_dict (dictionary, key, value):
    temp_list = dictionary.get(key)
    temp_list.append(value)
    dictionary[key] = temp_list
    return dictionary
def update_dict_tab_seperated (line, key_list, dictionary):
    line_tab_split_list = list(line.split("\t"))
    for key, value in zip(key_list, line_tab_split_list):
        value = value.replace("	","")
        dictionary.update(extend_list_in_dict(dictionary, key, value))
    return dictionary

def update_dict_semicolon_seperated (line, key_list, dictionary):
    line_split_by_semicolon_list = list(line.split(";"))
    #the first column still contains the tab_seperated data which needs to be removed
    tab_seperated_list = list(line_split_by_semicolon_list[0].split("\t"))
    line_split_by_semicolon_list[0]=tab_seperated_list[len(tab_seperated_list)-1]
    #the last column is removed to avoid problems. 
    tab_seperated_list = list(line_split_by_semicolon_list[len(line_split_by_semicolon_list)-1].split("\t"))
    line_split_by_semicolon_list[len(line_split_by_semicolon_list)-1]=tab_seperated_list[0]
    for key in key_list: 
        for column in line_split_by_semicolon_list:
            
            value = column.split("=")[1]
            potential_key = column.split("=")[0]
            
            if key == potential_key:
                
                dictionary.update(extend_list_in_dict(dictionary, key, value))
                break
                    
    return dictionary   

def update_dict_doubledot_seperated (line, key_list, dictionary):
    line_split_by_semicolon_list = list(line.split(";"))
    
    #only keep last element containing the doubledot split values + illumina + double dot keys
    last_colum = line_split_by_semicolon_list[len(line_split_by_semicolon_list)-1]
    #Split by tab and from this only keep the last element containing the doubledot split values
    last_colum = list(last_colum.split("\t"))
    value_str = last_colum[len(last_colum)-1]    
    value_list = value_str.split(":")
    
    #only keep the second last element containing the potential keys
    potential_key_str = last_colum[len(last_colum)-2]
    potential_key_list = potential_key_str.split(":")
    
    for potential_key, value in zip(potential_key_list, value_list):
        if potential_key in key_list:
            key = potential_key
            dictionary.update(extend_list_in_dict(dictionary, key, value))
        
    return dictionary

def turn_lines_into_df (lines):
    '''
    Takes lines from a freebayes vcf file, and converts them into a 
    pandas dataframe. 
    All values from the vcf file have their won column in this dataframe.     
    returns the datframe
    '''
    #create list of future columns
    Total_Columns_list = ["CHROM","POS","ID","REF","ALT","QUAL","FILTER","AB","ABP","AC",
                          "AF","AN","AO","CIGAR","DP","DPB","DPRA","EPP","EPPR",
                          "GTI","LEN","MEANALT","MQM","MQMR","NS","NUMALT","ODDS",
                          "PAIRED","PAIREDR","PAO","PQA","PQR","PRO","QA","QR","RO",
                          "RPL","RPP","RPPR","RPR","RUN","SAF","SAP","SAR","SRF","SRP","SRR","TYPE",
                          "GT","GL"]
    
    tab_seperated_list = ["CHROM","POS","ID","REF","ALT","QUAL","FILTER"]
        
    semicolon_seperated_list = ["AB","ABP","AC",
                          "AF","AN","AO","CIGAR","DP","DPB","DPRA","EPP","EPPR",
                          "GTI","LEN","MEANALT","MQM","MQMR","NS","NUMALT","ODDS",
                          "PAIRED","PAIREDR","PAO","PQA","PQR","PRO","QA","QR","RO",
                          "RPL","RPP","RPPR","RPR","RUN","SAF","SAP","SAR","SRF","SRP","SRR","TYPE"]
    
    doubledot_seperated_str = "GT:DP:QR:AO:QA:GL"
    doubledot_unique_list = ["GT","GL"]
    
    #Create dict with appropriate keys
    future_df_dict = {}
    for element in Total_Columns_list:
        future_df_dict[element] = []
        
    usable_part_of_document = False
    for line in lines:
        line = line.replace("\n","")
        #skip all lines containing a "#" -> only read lines actually containing data
        if usable_part_of_document == False:
            hastags = re.findall("#", line)
            if hastags == []:
                usable_part_of_document = True
            else:
                continue
        
        future_df_dict.update(update_dict_tab_seperated(line, tab_seperated_list, future_df_dict))
        future_df_dict.update(update_dict_semicolon_seperated(line, semicolon_seperated_list, future_df_dict))
        future_df_dict.update(update_dict_doubledot_seperated(line, doubledot_unique_list, future_df_dict))    
                                  
    df = pd.DataFrame(future_df_dict)    
    return df

def get_total_mutations (vcf_file_path):
    lines = read_VCF_file_to_lines(vcf_file_path)
    
    mutation_counter = 0
    
    usable_part_of_document = False
    for line in lines:
        line = line.replace("\n","")
        #skip all lines containing a "#" -> only read lines actually containing data
        if usable_part_of_document == False:
            hastags = re.findall("#", line)
            if hastags == []:
                usable_part_of_document = True
            else:
                continue
        if usable_part_of_document == True:
            mutation_counter += 1
    return mutation_counter

def get_list_from_vcf (vcf_file_path,list_name):
    lines = read_VCF_file_to_lines(vcf_file_path)
    df = turn_lines_into_df(lines)
    output_list = df[list_name].tolist()
    return output_list

def turn_fasta_into_list(fasta_path):
    with open(fasta_path, 'r') as file:
        lines = file.readlines()
    sequence = []
    for line in lines:
        line = line.replace("\n","")
        #skip all lines containing a "> -> only read lines actually containing data
        arrow = re.findall(">", line)
        if arrow != []:
            continue
        for char in line:
            sequence.append(char)
    return sequence    

def get_coresponding_file(variant_file,vcf_file_list):
    searched_name = variant_file.replace(".fa","")
    for vcf_file in vcf_file_list:
        search = re.findall(searched_name, vcf_file)
        if len(search) > 0:
            output = vcf_file
    return output

def get_variant_name(variant_file):
    name = variant_file.replace(".fa","")
    name_split = list(name.split("_"))
    name = "_".join(name_split[4:])
    return name

def get_prot_coding_region (gff_file_path):
    '''
    Function reads a gff file, and returns the lowest and highest postion of gene coding regions.
    '''
    lines = read_VCF_file_to_lines(gff_file_path)

    lower_limit_list = []
    upper_limit_list = []
    usable_part_of_document = False
    for line in lines:
        line = line.replace("\n","")
        #skip all lines containing a "#" -> only read lines actually containing data
        if usable_part_of_document == False:
            hastags = re.findall("#", line)
            if hastags == []:
                usable_part_of_document = True
            else:
                continue

        line_tab_split_list = list(line.split("\t"))
        #only perform operations if line is not empty and not preamble
        if usable_part_of_document == True and line != "":
            #append the entries if the line is representing a gene
            if line_tab_split_list[2] == "gene":
                lower_limit_list.append(line_tab_split_list[3])
                upper_limit_list.append(line_tab_split_list[4])
    lower_limit_list = [int(x) for x in lower_limit_list]
    upper_limit_list = [int(x) for x in upper_limit_list]
    lower_limit = min(lower_limit_list)
    upper_limit = max(upper_limit_list)
    
    return(lower_limit,upper_limit)

def get_header (fasta_path):
    '''
    Reads a fasta file and returns only the header. 
    '''
    with open(fasta_path, 'r') as file:
        lines = file.readlines()
    output_lines = []
    for line in lines:
        line = line.replace("\n","")
        #skip all lines NOT containing a ">" = only read lines actually containing data
        arrow = re.findall(">", line)
        if arrow != []:
            output_lines.append(line.replace(">",""))
    return output_lines  

def analyze_all_files (candidates_df,bam_dir, is_test, is_silent):
    runs_list = candidates_df["Run"].tolist()
    references_list = candidates_df["Reference"].tolist()
    reference_name_list = candidates_df["Name"].tolist()
    Avg_aln_identity_list = candidates_df["Avg_aln_identity"].tolist()
    Depth_list = candidates_df["Depth"].tolist()

    new_names_list = []
    new_runs_list = []
    new_references_list = []
    new_reference_name_list = []
    new_Avg_aln_identity_list = []
    new_Depth_list = []
    new_percentage_of_all_mutations_list = []
    new_all_mutations_list = []
    new_Variant_name_list = []
    new_quality_min_list = []
    new_quality_max_list = []
    new_quality_mean_list = []
    new_quality_std_list = []
    new_quality_0_list = []
    new_coverage_list = []
    new_cap_coverage_list = []


    variant_file_name_pattern = "*_Variant.fa"
    ref_replc_var_name_pattern = "*_RefReplc.fa"
    vcf_original_file_name_pattern = "*_freebayes_filtered_N15_C5_continuous.vcf"
    vcf_Variant_file_name_pattern = "*_Variant.vcf"

    index = 1
    for run, reference,reference_name,Avg_aln_identity,Depth  in zip(runs_list,
                                                                    references_list,
                                                                    reference_name_list,
                                                                    Avg_aln_identity_list, 
                                                                    Depth_list):
        #test condition
        if index > 3 and is_test:
            continue
        index += 1
        
        folder_path = os.path.join(bam_dir, run) 
        os.chdir(folder_path) 
        variant_files = glob.glob(variant_file_name_pattern)
        ref_replc_var_files = glob.glob(ref_replc_var_name_pattern)
        vcf_original_files= glob.glob(vcf_original_file_name_pattern) 
        vcf_Variant_files= glob.glob(vcf_Variant_file_name_pattern) 
        
        for vcf_original_file in vcf_original_files:
            reference_search = re.findall(reference, vcf_original_file)
            if len(reference_search) > 0:
                vcf_original_file_path = os.path.join(folder_path, vcf_original_file)
            else:
                vcf_original_file_path = []
                
            if vcf_original_file_path != []:
                original_mutations = get_total_mutations(vcf_original_file_path)            
        
        
        for variant_file in variant_files:
            reference_search = re.findall(reference, variant_file)
            if len(reference_search) > 0:
                variant_file_path = os.path.join(folder_path, variant_file)
            else:
                variant_file_path = []
                
            if variant_file_path != []:
                annotation_files = glob.glob("*.gff")
                for annotation_file in annotation_files:
                    reference_search = re.findall(reference, annotation_file)
                    if len(reference_search) > 0:
                        annotation_file_path = os.path.join(folder_path,annotation_file)
                    else:
                        annotation_file_path = []
                        
                    if annotation_file_path != []:
                        prot_coding_tupel = get_prot_coding_region(annotation_file_path)
                        Rep_Cap_standard = (prot_coding_tupel[0]-1,prot_coding_tupel[1]-1,prot_coding_tupel[1]-prot_coding_tupel[0])
                        ref_replc_var_file = get_coresponding_file(variant_file,ref_replc_var_files)
                        ref_replc_var_file_path = os.path.join(folder_path, ref_replc_var_file)
                        
                        vcf_Variant_file = get_coresponding_file(variant_file,vcf_Variant_files)
                        vcf_Variant_file_path = os.path.join(folder_path,vcf_Variant_file)
                        variant_mutations = get_total_mutations(vcf_Variant_file_path)
                        quality_tupel = analyze_quality(get_list_from_vcf(vcf_Variant_file_path,"QUAL"))

                        variant_seq = "".join(turn_fasta_into_list(variant_file_path))
                        ref_replc_seq = "".join(turn_fasta_into_list(ref_replc_var_file_path))
                        Rep_cap = find_Rep_Cap(ref_replc_seq)
                        Cap = Rep_cap[1]
                        coverage = round(100-get_N_percentage(variant_seq)[1],3)
                        Cap_coverage = round(100-get_N_Cap_percentage(variant_seq,Cap[0],Cap[1])[1],3)
                        mutation_percentage = round(variant_mutations/original_mutations*100,3)
                        
                        new_name = get_header(variant_file_path)[0].split(",")[0]
                        new_names_list.append(new_name)
                        new_runs_list.append(run)
                        new_references_list.append(reference)
                        new_reference_name_list.append(reference_name)
                        new_Avg_aln_identity_list.append(Avg_aln_identity)
                        new_Depth_list.append(Depth)
                        new_all_mutations_list.append(variant_mutations)
                        new_percentage_of_all_mutations_list.append(mutation_percentage)           
                        new_Variant_name_list.append(get_variant_name(variant_file))
                        new_quality_min_list.append(quality_tupel[0])
                        new_quality_max_list.append(quality_tupel[1])
                        new_quality_mean_list.append(quality_tupel[2])
                        new_quality_std_list.append(quality_tupel[3])
                        new_quality_0_list.append(quality_tupel[4])
                        new_coverage_list.append(coverage)
                        new_cap_coverage_list.append(Cap_coverage)
                        if not is_silent:
                            print(variant_file)
                            print("% of mutations this strains has(compared to before strain seperation): ",mutation_percentage)
                            print("% of genome not covered: ",round(get_N_percentage(variant_seq)[1],2))
                            print("Rep and Cap in format (Start,End,Length): ",Rep_cap)
                            print("Expected prot coding region (reference):  ",Rep_Cap_standard)
                            print("% of Cap gene not covered",round(get_N_Cap_percentage(variant_seq,Cap[0],Cap[1])[1],2))
                            print("")
    #print(new_percentage_of_all_mutations_list)
    Variants_df = pd.DataFrame({"Name":new_names_list,
                                "Run":new_runs_list,
                                "Reference":new_references_list,
                                "Ref_Name":new_reference_name_list,
                                "Variant_name":new_Variant_name_list,
                                "Avg_aln_identity":new_Avg_aln_identity_list,
                                "Depth":new_Depth_list,
                                "Variant_Mutations":new_all_mutations_list,
                                "%_of_total_Mutations":new_percentage_of_all_mutations_list,
                                "Coverage":new_coverage_list,
                                "Cap_Coverage":new_cap_coverage_list,
                                "Quality_mean":new_quality_mean_list,
                                "Qual_std":new_quality_std_list,
                                "Qual_min": new_quality_min_list,
                                "Qual_max":new_quality_max_list,
                                "Qual_0_count":new_quality_0_list}) 
    Variants_df.to_excel(os.path.join(bam_dir, "Results", "Variants.xlsx"))

bam_dir = Path(args.input)
candidates_path = os.path.join(args.input, "Results", "candidates.xlsx")
candidates_df = pd.DataFrame(pd.read_excel(candidates_path, engine='openpyxl'))
candidates_df = candidates_df[candidates_df['Run'].notna()]
analyze_all_files (candidates_df,bam_dir, args.test, args.silent)