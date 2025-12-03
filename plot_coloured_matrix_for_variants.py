import math
import numpy as np
import pandas as pd
import re #for extracting strings in brackets
from pathlib import Path
import os
import glob
import argparse
from matplotlib import pyplot as plt
from Bio.Seq import Seq

class Error(Exception):
    """Base class for other exceptions"""
    pass

class UnknownReference(Error):
    """Raised when the lower frequency is bigger than the higher"""
    pass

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

def turn_lines_into_df_monomorphic (lines):
    #create list of future columns
    Total_Columns_list = ["CHROM","POS","ID","REF","ALT","QUAL","FILTER","DP"]
    
    tab_seperated_list = ["CHROM","POS","ID","REF","ALT","QUAL","FILTER"]
        
    semicolon_seperated_list = ["DP"]
    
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
            
                                  
    df = pd.DataFrame(future_df_dict)    
    return df

def turn_fasta_into_list(fasta_path):
    '''
    Reads a fasta file and returns only the sequence. 
    '''
    with open(fasta_path, 'r') as file:
        lines = file.readlines()
    sequence = []
    for line in lines:
        line = line.replace("\n","")
        #skip all lines containing a ">" = only read lines actually containing data
        arrow = re.findall(">", line)
        if arrow != []:
            continue
        for char in line:
            sequence.append(char)
    return sequence    

def build_box_list (ref_list,vcf_df,mono_df):
    '''
    Function to build a list for the heatmap generation. 
    Each position is checked and assigned a value.
    -1 = no coverage
    0 = identical to reference
    1 = mutation
    Returns: (box_list, shift_list, new_sequence)
    '''
    alt_pos_list = vcf_df["POS"].tolist()
    alt_alt_list = vcf_df["ALT"].tolist()
    alt_ref_list = vcf_df["REF"].tolist()
    alt_qual_list = vcf_df["QUAL"].tolist()
    mono_pos_list = mono_df["POS"].tolist()
    mono_ref_list = mono_df["REF"].tolist()
    mono_dp_list = mono_df["DP"].tolist()
    '''
    for check_dp, check_ref in zip(mono_dp_list,mono_ref_list):
        if int(check_dp) <= 4 and len(check_ref) > 1:
            print("THIS IS AN ISSUE!!! FUUUUUUUUCK!") # it isn't actually an issue, I accounted for it (definitly on purpose)
    '''
    box_list = [] # counts number of mutations, or sets -1 for low read depth
    shift_list = [] #Counts the shift at every position.
    new_sequence = "" 
    shift = 0
    frameshift = 0
    #iterate through all nucleotides of the reference
    for i in range(len(ref_list)):
        position = i + shift + 1
        #find the matching mono and alt positions
        found_alt = False
        for alt_pos, alt_alt, alt_ref,alt_qual in zip(alt_pos_list,alt_alt_list,alt_ref_list,alt_qual_list):
            #if we are not at the correct position, continue.
            if int(alt_pos) != position:
                continue
            else: #if we are at the correct position, save the information about it as c_*. 
                c_alt_pos = alt_pos
                c_alt_alt = alt_alt
                c_alt_ref = alt_ref
                c_alt_qual = alt_qual
                found_alt = True
                
                
        found_mono = False
        for mono_pos,mono_ref,mono_dp in zip(mono_pos_list,mono_ref_list,mono_dp_list):
            #if we are not at the correct position, continue.
            if int(mono_pos) != position:
                continue
            else:  #if we are at the correct position, save the information about it as c_*.  
                c_mono_pos = mono_pos
                c_mono_ref = mono_ref
                c_mono_dp = mono_dp
                found_mono = True
        #Add the mutation to the new sequence, if there is a mutation
        if found_alt == True:
            new_sequence += c_alt_alt
            shift += len(c_alt_ref) - 1
            frameshift += len(c_alt_alt) - len(c_alt_ref)
            '''
            if len(c_alt_alt) != len(c_alt_ref):
                print(frameshift)
            '''
            if len(c_alt_alt) > len(c_alt_ref) or len(c_alt_alt) == len(c_alt_ref):
                for char in c_alt_alt:
                    box_list.append(1)
                    shift_list.append(frameshift)
            else:
                for char in c_alt_ref:
                    box_list.append(1)
                    shift_list.append(frameshift)
                     
            
        #if there is no mutation:
        else:
            #and we found a corresponding monomorphic position
            if found_mono == True:
               #read depth is too low
                if int(c_mono_dp) <= 4:
                    new_sequence += ref_list[i+shift]                  
                    box_list.append(-1)
                    shift_list.append(frameshift)
                #read depth is sufficient
                else:
                    shift += len(c_mono_ref) - 1
                    for char in c_mono_ref:                        
                        box_list.append(0)
                        shift_list.append(frameshift)
                    new_sequence += c_mono_ref
                    
            #if there is no corresponding monormphic position, the read depth is 0
            else:               
                box_list.append(-1)
                shift_list.append(frameshift)
                new_sequence += ref_list[i+shift]
        
        if (i + shift + 2) > len(ref_list):
            break
    
    return (box_list,shift_list,new_sequence)


def get_new_name (run,reference, variant_number, variant_file_name,ref_index_list = [0,0,0,0,0],run_ref_list = []):
    '''
    generate a new name based on: LL-shortened_reference-run_number.variant_number
    '''
    reference_list = ["NC_001729.1","NC_006152.1","NC_002077.1","NC_006260.1","NC_004828.1"]
    short_name_list = ["H3","H5","H1","H7","A865"]

    if reference not in reference_list:
        raise UnknownReference(reference)

    #combine run and reference into one run_ref string
    run_ref = run + reference
    #check if the run_ref string already exists (use ref_index) or not (increase ref_index)
    if run_ref in run_ref_list:
        for reference_compare, index in zip (reference_list, ref_index_list):
            if reference_compare == reference:
                ref_index = index
    else: 
        run_ref_list.append(run_ref)
        list_index = 0
        change_list_at_index = 0
        for reference_compare, index in zip (reference_list, ref_index_list):
            if reference_compare == reference:                
                ref_index = index + 1
                change_list_at_index = list_index
            list_index += 1
        ref_index_list[change_list_at_index] = ref_index_list[change_list_at_index] + 1
       
    
    
    for reference_compare, short_name in zip(reference_list, short_name_list):
        if reference_compare == reference:
            shortened_reference = short_name

    new_name = "LL-" + shortened_reference + "-" + str(ref_index) + "." + str(variant_number)
    new_name = new_name + ", " + variant_file_name
    
    return (new_name, ref_index_list,run_ref_list)


def get_box_list_for_all_files (candidates_df,bam_dir, is_test):
    '''
    Create a list of tupels.
    Each tupel hast the form (name, list of "-1,0,1" for each postion)
    -1 = no coverage
    0 = identical to reference
    1 = mutation

    Returns: List of tupels for all files. 
    Tupels contain: (Name, box_list, shift_list, sequence, reference_sequence, reference_name)
    '''
    runs_list = candidates_df["Run"].tolist()
    references_list = candidates_df["Reference"].tolist()
    variant_file_name_pattern = "*_Variant.vcf"
    mono_file_name_pattern = "*_monomorphic.vcf"
    
    box_list_tupel_list = []
    #declare starting postions for the get_new_name function
    ref_index_list = [0,0,0,0,0]
    run_ref_list = []
    index = 1
    for run, reference in zip(runs_list, references_list):

        #test condition
        if index > 4 and is_test:
            continue
        index += 1        

        folder_path = os.path.join(bam_dir,run) 
        os.chdir(folder_path) 
        variant_files = glob.glob(variant_file_name_pattern)
        reference_file_name_pattern = reference + ".fa"
        reference_files = glob.glob(reference_file_name_pattern)
        mono_files = glob.glob(mono_file_name_pattern)
        
        for mono_file in mono_files:
            reference_search = re.findall(reference, mono_file)
            if len(reference_search) > 0:
                mono_file_path = os.path.join(folder_path,mono_file)
            else:
                mono_file_path = []
            if mono_file_path != []:
                mono_df = turn_lines_into_df_monomorphic(read_VCF_file_to_lines(mono_file_path))
                
        for reference_file in reference_files:
            reference_search = re.findall(reference, reference_file)
            Variant_exclude = re.findall("Variant", reference_file)
            if len(Variant_exclude) > 0:
                continue
            if len(reference_search) > 0:
                reference_file_path = os.path.join(folder_path,reference_file)
            else:
                reference_file_path = []
            if reference_file_path != []:
                reference_sequence_list = turn_fasta_into_list(reference_file_path)
        variant_number = 1
        for variant_file in variant_files:
            reference_search = re.findall(reference, variant_file)
            if len(reference_search) > 0:
                variant_file_path = os.path.join(folder_path,variant_file)
            else:
                variant_file_path = []
                
            if variant_file_path != []:                   
                variant_df = turn_lines_into_df(read_VCF_file_to_lines(variant_file_path))
                box_tupel = build_box_list(reference_sequence_list,variant_df,mono_df)
                box_list = box_tupel[0]
                shift_list = box_tupel[1]
                new_sequence = box_tupel[2]
                variant_file_name = variant_file.replace(".vcf","")
                new_name_tupel = get_new_name(run,reference, variant_number, variant_file_name,ref_index_list, run_ref_list)
                new_name = new_name_tupel[0].split(",")[0]
                ref_index_list = new_name_tupel[1]
                run_ref_list = new_name_tupel[2]
                new_name_box_list_tupel = (new_name, box_list, shift_list,new_sequence,reference_sequence_list,reference)
                box_list_tupel_list.append(new_name_box_list_tupel)
                
                print("Done with: " + variant_file_name)
                variant_number += 1
    return box_list_tupel_list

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

def get_Rep_Cap_for_all_files (candidates_df,bam_dir, is_test, is_silent):

    '''
    Returns a tupel of two lists. One containing the Rep gene of all files
    and one containting the Cap genes of all files
    Cap and Rep in the form: (Start, stop, length)
    '''
    runs_list = candidates_df["Run"].tolist()
    references_list = candidates_df["Reference"].tolist()
    
    Cap_list = []
    Rep_list = []

    variant_file_name_pattern = "*_Variant.fa"
    ref_replc_var_name_pattern = "*_RefReplc.fa"

    index = 1
    for run, reference  in zip(runs_list, references_list):
        #test condition
        if index > 4 and is_test:
            
            continue
        index += 1
        
        folder_path = os.path.join(bam_dir, run) 
        os.chdir(folder_path) 
        variant_files = glob.glob(variant_file_name_pattern)
        ref_replc_var_files = glob.glob(ref_replc_var_name_pattern)
         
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
                        ref_replc_var_file = get_coresponding_file(variant_file,ref_replc_var_files)
                        ref_replc_var_file_path = os.path.join(folder_path, ref_replc_var_file)
                        
                        ref_replc_seq = "".join(turn_fasta_into_list(ref_replc_var_file_path))
                        Rep_cap = find_Rep_Cap(ref_replc_seq)
                        Cap = Rep_cap[1]
                        Rep = Rep_cap[0]
                        Cap_list.append(Cap)
                        Rep_list.append(Rep)
                        
                        if not is_silent:
                            print(variant_file)
    return (Rep_list,Cap_list)
    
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

def get_Gene_box_list (box_list_tupel_list, Gene_list):
    '''
    Creates a list containing one tupel for all files
    tupel in the form (name,gene_Box_sequence,gene_shift_sequence,gene_NT_sequence)
    '''
    Gene_box_list = []
    for box_list_tupel,gene in zip(box_list_tupel_list, Gene_list):
        name = box_list_tupel[0]
        gene_box_sequence = box_list_tupel[1][gene[0]:gene[1]+1]
        gene_shift_sequence = box_list_tupel[2][gene[0]:gene[1]+1]
        gene_NT_sequence = box_list_tupel[3][gene[0]:gene[1]+1]
        reference_sequence = box_list_tupel[4]
        reference_name = box_list_tupel[5]
        gene_box = (name,gene_box_sequence,gene_shift_sequence,gene_NT_sequence,reference_sequence,reference_name)
        
        Gene_box_list.append(gene_box)
    return Gene_box_list

def make_df_with_box_bars (gene_box_list):    
    box_list = []
    name_list = []
    for element in gene_box_list:
        #if index >= 3:
            #continue
        box_list.append(element[1])
        name_list.append(element[0])
    
    df = pd.DataFrame(box_list)
    df.index = name_list
    return df

def split_by_reference_hq (gene_box_list, high_quality_df, ouput_path,gene_name):
    hq_gene_box_list = []
    good_name_list = high_quality_df["Name"].tolist()
    reference_short_list = ["H1","H3","H5","H7","A865"]
    for gene_box in gene_box_list:
        if gene_box[0] in good_name_list:
            hq_gene_box_list.append(gene_box)
        
    for reference in reference_short_list:
        ref_split_gene_box_list = []
        ref_split_name_list = []
        for gene_box in hq_gene_box_list:
            search = re.findall(reference, gene_box[0])
            if search != []:
               ref_split_gene_box_list.append(gene_box[1])  
               ref_split_name_list.append(gene_box[0])   
        df = pd.DataFrame(ref_split_gene_box_list)
        df.index = ref_split_name_list
        csv_name = gene_name + "_heatmap_HQonly_ref_" + reference + ".csv"
        output_csv_path = os.path.join(ouput_path, csv_name)
        df.to_csv(output_csv_path)

def split_by_reference (gene_box_list, ouput_path,gene_name):
    
    reference_short_list = ["H1","H3","H5","H7","A865"]
            
    for reference in reference_short_list:
        new_gene_box_list = []
        
        ref_split_name_list = []
        for gene_box in gene_box_list:
            search = re.findall(reference, gene_box[0])
            if search != []:
               new_gene_box_list.append(gene_box[1])  
               ref_split_name_list.append(gene_box[0])   
        df = pd.DataFrame(new_gene_box_list)
        df.index = ref_split_name_list
        csv_name = gene_name + "_heatmap_ref_" + reference + ".csv"
        output_csv_path = os.path.join(ouput_path, csv_name)
        df.to_csv(output_csv_path)

def find_gff_file_path (reference,candidates_df, bam_dir):
    runs_list = candidates_df["Run"].tolist()
    gff_file_name = reference + ".gff"
    for run in runs_list:
        folder_path = os.path.join(bam_dir, run)
        os.chdir(folder_path)
        reference
        gff_files = glob.glob(gff_file_name)
        if len(gff_files) != 0:
            gff_file = gff_files[0]
            gff_file_path = os.path.join(folder_path, gff_file)
            break
    return gff_file_path

def get_protein_box(box_list, shift_list, sequence, reference_sequence, name):
    frameshift_list = [math.trunc(x/3) for x in shift_list]
    frameshift_list = [x*3 for x in frameshift_list]
    #ref_aa_sequence = Seq(reference_sequence).translate()
    #aa_sequence = Seq(sequence).translate()
    protein_box = []
    ref_pos = 0
    seq_pos = 0 
    i = 0 
    #print(frameshift_list)
    old_frameshift = frameshift_list[2]
    
    #This for loop is the "solution" to the box_list[i] going out of range. 
    #Somtimes, when there are lot's of deletions and insertions the index i goes out of range
    # aka the box_list and shift_list are 6 entries to small. 
    #I don't know why this happens.
    #and this "fix" might cause inaccuracy at the last 1-4 amino acids. 
    for k in range(12):
        box_list.append(1)
        frameshift_list.append(frameshift_list[len(frameshift_list)-1])
    
    while ref_pos < len(reference_sequence) and seq_pos < len(sequence):
        try:
            if box_list[i] == -1 or box_list[i+1] == -1 or box_list[i+2] == -1:
                
                low_coverage = True
            else: 
                low_coverage = False
        except IndexError:
            print(name)
            print("i=", i, "  seq_pos=", seq_pos, "   ref_pos=", ref_pos)
            print("Boxlenght=",len(box_list),"   Shiftlen=", len(shift_list), "   sequencelen=", len(sequence), "   refseqlen=",len(reference_sequence))
            raise IndexError
        if old_frameshift != frameshift_list[i+2]:
            if low_coverage == False:
                protein_box.append(1)
            else: 
                protein_box.append(-1)
            if old_frameshift > frameshift_list[i+2]:
                ref_pos += 3
                i += 3
            else:
                seq_pos += 3
                i += 3
            old_frameshift = frameshift_list[i+2]
            continue
        aa = Seq(sequence[seq_pos:seq_pos+3]).translate()
        ref_aa = Seq(reference_sequence[ref_pos:ref_pos+3]).translate()
        if low_coverage == False:
            if aa == ref_aa:
                protein_box.append(0)
            else: 
                protein_box.append(1)
        else: 
            protein_box.append(-1)

        seq_pos += 3
        ref_pos += 3
        i += 3
    return protein_box

    

def get_protein_box_list (box_tupel_list):
    
    protein_Cap_box_list = []
    protein_Rep_box_list = []
    for box_tupel in box_tupel_list:
        name = box_tupel[0]
        box_list = box_tupel[1]
        shift_list = box_tupel[2]
        NT_sequence = box_tupel[3]
        reference_sequence = "".join(box_tupel[4])
        reference = box_tupel[5]
        reference_Rep_Cap = find_Rep_Cap(reference_sequence)
        Rep_Cap = find_Rep_Cap(NT_sequence)
        Rep = Rep_Cap[0]
        Cap = Rep_Cap[1]

        Rep_sequence = NT_sequence[Rep[0]:Rep[1]+1]
        Cap_sequence = NT_sequence[Cap[0]:Cap[1]+1]

        reference_Rep = reference_Rep_Cap[0]
        reference_Cap = reference_Rep_Cap[1]

        reference_Rep_sequence = reference_sequence[reference_Rep[0]:reference_Rep[1]+1]
        reference_Cap_sequence = reference_sequence[reference_Cap[0]:reference_Cap[1]+1]

        Rep_shift = shift_list[Rep[0]:Rep[1]+1]
        reset_Rep_shift = [x - Rep_shift[0] for x in Rep_shift]
        Cap_shift = shift_list[Cap[0]:Cap[1]+1]
        reset_Cap_shift = [x - Cap_shift[0] for x in Cap_shift]
        Rep_box = box_list[Rep[0]:Rep[1]+1]
        Cap_box = box_list[Cap[0]:Cap[1]+1]
        Rep_prot_box = get_protein_box(Rep_box, reset_Rep_shift, Rep_sequence, reference_Rep_sequence, name)
        Cap_prot_box = get_protein_box(Cap_box, reset_Cap_shift, Cap_sequence, reference_Cap_sequence, name)
        protein_Cap_box_list.append((name,Cap_prot_box))
        protein_Rep_box_list.append((name,Rep_prot_box))

    return (protein_Rep_box_list,protein_Cap_box_list)
def read_file_to_lines(file_path):    
      
    with open(file_path, 'r') as file:

        lines = file.readlines()
                    
    return lines

def strip_line (line):
    split_line = line.split("\t")
    stripped_line = split_line[len(split_line)-2]
    stripped_line = re.findall("\s(.*)", stripped_line)[0]
    stripped_line = stripped_line.replace(" ","")
    return(stripped_line)
    

def extract_reference_sequence (lines):
    reference_list = ["Avian-AAV-VR865","AAV-1","AAV-3","AAV-5","AAV-7"]
    ref_lines = []
    sequence_list = []
    for line in lines:
        for reference in reference_list:
            ref_search = re.findall(reference, line)
            if len(ref_search) != 0:
                true_ref = reference
    for line in lines:
        ref_search = ref_search = re.findall(true_ref, line)
        if len(ref_search) != 0:
            ref_lines.append(strip_line(line))
    for line in ref_lines:
        for char in line:
            sequence_list.append(char)
    
    return (true_ref, sequence_list)

def get_variant_name_list(lines):
    variant_name_list = []
    line_number = 1
    stop = False
    for line in lines:
        if line_number >= 4 and stop == False:
            split_line = line.split("\t")
            if len(split_line) > 1:
                name = re.findall("(.*)\s", split_line[0])[0]
                name = name.replace(" ","")
                variant_name_list.append(name)
            else:
                stop = True
        line_number += 1
            
    return variant_name_list
    
    
def extract_sequences_list (lines):
    reference_list = ["Avian-AAV-VR865","AAV-1","AAV-3","AAV-5","AAV-7"]
    not_ref_lines = []
    usable_lines = []
    variant_name_list = []
    sequence_list = []
    
    for line in lines:
        for reference in reference_list:
            ref_search = re.findall(reference, line)
            if len(ref_search) != 0:
                true_ref = reference
    for line in lines:
        ref_search = ref_search = re.findall(true_ref, line)
        if len(ref_search) == 0:
            not_ref_lines.append(line)
    variant_name_list = get_variant_name_list(not_ref_lines)
    
    for variant_name in variant_name_list:
        variant_line_list = []
        variant_sequence_list = []
        for line in not_ref_lines:
            
            search = re.findall(variant_name, line)
            if len(search) != 0:
                variant_line_list.append(strip_line(line))
            
        
        for line in variant_line_list:
            for char in line:
                variant_sequence_list.append(char)
        sequence_list.append(variant_sequence_list)
    return (variant_name_list,sequence_list)
def get_mutation_box (reference_sequence, sequence):
    box_list = []
    for ref_char, seq_char in zip(reference_sequence,sequence):
        if ref_char == seq_char:
            box_list.append(0)
        else:
            box_list.append(1)
    return box_list

def combine_mutation_box_and_box (mutation_box_list, box_list):
    true_box_list = []
    box_list_counter = 0
    mutation_box_list_counter = 0
    over_limit_counter = 0
    while mutation_box_list_counter < len(mutation_box_list):
        try:
            if box_list[box_list_counter] == -1 or box_list[box_list_counter+1] == -1 or box_list[box_list_counter+2] == -1:
                true_box_list.append(-1)
            else:
                true_box_list.append(mutation_box_list[mutation_box_list_counter])
        except IndexError:
            true_box_list.append(mutation_box_list[mutation_box_list_counter])
            over_limit_counter += 3
        box_list_counter += 3
        mutation_box_list_counter += 1
    print("List index in combine_mutation_box_and_box over limit: ",over_limit_counter)
    return true_box_list
        
def get_mutation_box_list_for_all (folder_path,file_pattern):
    mutation_box_list = []
    os.chdir(folder_path) 
    alignment_files = glob.glob(file_pattern)
    for alignment_file in alignment_files:
        alignment_file_path = os.path.join(folder_path, alignment_file)
        alignment_file_lines = read_file_to_lines(alignment_file_path)
        
        reference_sequence = extract_reference_sequence(alignment_file_lines)[1]
        
        sequences_tup_list = extract_sequences_list(alignment_file_lines)        
        name_list = sequences_tup_list[0]
        sequences_list = sequences_tup_list[1]
        for name, sequence in zip(name_list, sequences_list):
            mutation_box = get_mutation_box(reference_sequence,sequence)
            mutation_box_list.append((name, mutation_box))
    return mutation_box_list
            
def get_true_box_for_all_box_tup_lists (box_list,mutation_box_list):
    true_box_list = []
    for box in box_list:
        box_name = box[0]
        box_heatmap = box[1]
        for mutation_box in mutation_box_list:
            mutation_box_name = mutation_box[0]
            mutation_box_heatmap = mutation_box[1]
            if box_name == mutation_box_name:
                print("get_true_box for: ",box_name)
                true_box = combine_mutation_box_and_box(mutation_box_heatmap,box_heatmap)
                true_box_list.append((box_name, true_box))
    return true_box_list
        
        
        
    
    
bam_dir = Path(args.input)#
Path(os.path.join(args.input, "Heatmaps")).mkdir(parents=True, exist_ok=True)
high_quality_path = "/home/lukas/Documents/Bsc/Github_Folder/Baechelor_Thesis/Results_copy/high_quality_novel_variants.ods"
alignment_folder_path = "/home/lukas/Documents/Bsc/Github_Folder/Baechelor_Thesis/Results_copy/Philogenetic_Analysis/Heatmap_generation/Alignment"

high_quality_df = pd.DataFrame(pd.read_excel(high_quality_path, engine="odf"))
candidates_path = os.path.join(bam_dir, "Results", "candidates.xlsx")
candidates_df = pd.DataFrame(pd.read_excel(candidates_path, engine='openpyxl'))
candidates_df = candidates_df[candidates_df['Run'].notna()]
box_list_tupel_list = get_box_list_for_all_files (candidates_df,bam_dir, args.test)

for element in box_list_tupel_list:
    if len(element[1]) <3 :
        print("error in get_box_list_for_all_files")
        break

Rep_Cap_list = get_Rep_Cap_for_all_files(candidates_df,bam_dir, args.test, args.silent)
Rep_list = Rep_Cap_list[0]
Cap_list = Rep_Cap_list[1]

Rep_box_list = get_Gene_box_list(box_list_tupel_list, Rep_list)
Cap_box_list = get_Gene_box_list(box_list_tupel_list, Cap_list)

for element in Cap_box_list:
    if len(element[1]) <3 :
        print("error in get_Gene_box_list")
        break

df = make_df_with_box_bars(box_list_tupel_list)
complete_sequence_output_path = os.path.join(bam_dir, "Heatmaps", "complete_NT_sequence_heatmap.csv")
df.to_csv(complete_sequence_output_path)

df = make_df_with_box_bars(Rep_box_list)
Rep_output_path = os.path.join(bam_dir, "Heatmaps", "Rep_gene_NT_heatmap.csv")
df.to_csv(Rep_output_path)

df = make_df_with_box_bars(Cap_box_list)
Cap_output_path = os.path.join(bam_dir, "Heatmaps", "Cap_gene_NT_heatmap.csv")
df.to_csv(Cap_output_path)

#Generate individual Heatmap csv files for Rep Gene
split_by_reference_hq(Rep_box_list, high_quality_df, os.path.join(bam_dir, "Heatmaps"), "Rep_NT")
split_by_reference(Rep_box_list, os.path.join(bam_dir, "Heatmaps"), "Rep_NT")

#Generate individual Heatmap csv files for Cap Gene
split_by_reference_hq(Cap_box_list, high_quality_df, os.path.join(bam_dir, "Heatmaps"), "Cap_NT")
split_by_reference(Cap_box_list, os.path.join(bam_dir, "Heatmaps"), "Cap_NT")

#Generate individual Heatmap csv files for Entire Sequence
split_by_reference_hq(box_list_tupel_list, high_quality_df, os.path.join(bam_dir, "Heatmaps"), "Complete_NT_Sequence")
split_by_reference(box_list_tupel_list, os.path.join(bam_dir, "Heatmaps"), "Complete_NT_Sequence")

#protein_box_list_tupel = get_protein_box_list(box_list_tupel_list)
#protein_Cap_box_list = protein_box_list_tupel[1]
#protein_Rep_box_list = protein_box_list_tupel[0]
mutation_Cap_box_list = get_mutation_box_list_for_all (alignment_folder_path,"*_Cap.clustal_num")
mutation_Rep_box_list = get_mutation_box_list_for_all (alignment_folder_path,"*_Rep.clustal_num")
protein_Rep_box_list = get_true_box_for_all_box_tup_lists(Rep_box_list,mutation_Rep_box_list)
protein_Cap_box_list = get_true_box_for_all_box_tup_lists(Cap_box_list,mutation_Cap_box_list)


df = make_df_with_box_bars(protein_Rep_box_list)
Rep_prot_output_path = os.path.join(bam_dir, "Heatmaps", "Rep_gene_AA_heatmap.csv")
df.to_csv(Rep_prot_output_path)

df = make_df_with_box_bars(protein_Cap_box_list)
Cap_prot_output_path = os.path.join(bam_dir, "Heatmaps", "Cap_gene_AA_heatmap.csv")
df.to_csv(Cap_prot_output_path)

split_by_reference_hq(protein_Cap_box_list, high_quality_df, os.path.join(bam_dir, "Heatmaps"), "Cap_AA")
split_by_reference(protein_Cap_box_list, os.path.join(bam_dir, "Heatmaps"), "Cap_AA")

split_by_reference_hq(protein_Rep_box_list, high_quality_df, os.path.join(bam_dir, "Heatmaps"), "Rep_AA")
split_by_reference(protein_Rep_box_list, os.path.join(bam_dir, "Heatmaps"), "Rep_AA")
