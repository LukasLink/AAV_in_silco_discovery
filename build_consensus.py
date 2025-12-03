import math
import numpy as np
import pandas as pd
import re #for extracting strings in brackets
from pathlib import Path
import os
import glob
import argparse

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
parser.add_argument("-RR", "--ReferenceReplace", 
                    action ="store_true",
                    required=False, 
                    help="Replace all Regions of low read depth with reference nucleotide instead of N")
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

def build_consensus_sequence (ref_list,vcf_df,mono_df,refrence_replace = False):
    '''
    Function to build the new consensus sequence from the vcf file, the monomorphic file 
    and the reference. It takes the all mutations from the vcf file, and replaces the rest
    with the Refrence, if the corresponding position in the monomorphic file has at least a depth
    of 5. If it has not a depth of 5 or more, the position is replaced with either an "N" or 
    the corresponding nucleotide from the refrence, depending on the option reference_replace.

    Returns: (consensus sequence, quality_list)
    '''
    alt_pos_list = vcf_df["POS"].tolist()
    alt_alt_list = vcf_df["ALT"].tolist()
    alt_ref_list = vcf_df["REF"].tolist()
    alt_qual_list = vcf_df["QUAL"].tolist()
    mono_pos_list = mono_df["POS"].tolist()
    mono_ref_list = mono_df["REF"].tolist()
    mono_dp_list = mono_df["DP"].tolist()
    new_sequence = ""
    Qual_list = []
    shift = 0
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
            Qual_list.append(c_alt_qual)
            shift += len(c_alt_ref) - 1
        #if there is no mutation:
        else:
            #and we found a corresponding monomorphic position
            if found_mono == True:
               #read depth is too low
                if int(c_mono_dp) <= 4:
                                      
                    if refrence_replace == False:
                        new_sequence += "N"
                    else:
                        new_sequence += ref_list[i+shift]
                #read depth is sufficient
                else:
                    new_sequence += c_mono_ref
                    shift += len(c_mono_ref) - 1
            #if there is no corresponding monormphic position, the read depth is 0
            else:
               
                if refrence_replace == False:
                        new_sequence += "N"
                else:
                    new_sequence += ref_list[i+shift]
        if (i + shift + 2) > len(ref_list):
            break
    return (new_sequence, Qual_list)

def write_fasta(sequence, variant_name, output_path):
    header = ">" + variant_name + ", complete genome" + "\n"
    new_lines = []
    new_lines.append(header)
    line_break_counter = 0
    new_line = ""
    for index in range(len(sequence)):
        if line_break_counter >= 69:
            new_line += sequence[index] + "\n"
            new_lines.append(new_line)
            line_break_counter = 0
            new_line = ""
            
        else:
            new_line += sequence[index]
            line_break_counter += 1
    if new_line != "":
            new_line += "\n"
            new_lines.append(new_line)
        
    with open(output_path, 'w') as file:
        for line in new_lines:
            file.write(line)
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


def build_consensus_for_all_files (candidates_df,bam_dir, is_test, ref_repl):
    '''
    Run the consensus builder for all variant files within the bamDir file structure
    '''
    runs_list = candidates_df["Run"].tolist()
    references_list = candidates_df["Reference"].tolist()
    variant_file_name_pattern = "*_Variant.vcf"
    mono_file_name_pattern = "*_monomorphic.vcf"
    reference_file_name_pattern = "*.fa"
    #declare starting postions for the get_new_name function
    ref_index_list = [0,0,0,0,0]
    run_ref_list = []
    index = 1
    for run, reference in zip(runs_list, references_list):

        #test condition
        if index > 3 and is_test:
            continue
        index += 1        

        folder_path = os.path.join(bam_dir,run) 
        os.chdir(folder_path) 
        variant_files = glob.glob(variant_file_name_pattern)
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
                if ref_repl == False:                    
                    variant_df = turn_lines_into_df(read_VCF_file_to_lines(variant_file_path))
                    seq_tupel = build_consensus_sequence(reference_sequence_list,variant_df,mono_df,refrence_replace = False)
                    variant_file_name = variant_file.replace(".vcf","")
                    new_name_tupel = get_new_name(run,reference, variant_number, variant_file_name,ref_index_list, run_ref_list)
                    new_name = new_name_tupel[0]
                    ref_index_list = new_name_tupel[1]
                    run_ref_list = new_name_tupel[2]
                    output_path = variant_file_path.replace(".vcf",".fa")
                    write_fasta(seq_tupel[0],new_name,output_path)
                
                if ref_repl == True:                    
                    variant_df = turn_lines_into_df(read_VCF_file_to_lines(variant_file_path))
                    seq_tupel = build_consensus_sequence(reference_sequence_list,variant_df,mono_df, refrence_replace = True)
                    variant_file_name = variant_file.replace(".vcf","_RefReplc")
                    new_name_tupel = get_new_name(run,reference, variant_number, variant_file_name,ref_index_list, run_ref_list)
                    new_name = new_name_tupel[0]
                    ref_index_list = new_name_tupel[1]
                    run_ref_list = new_name_tupel[2]
                    output_path = variant_file_path.replace(".vcf","_RefReplc.fa")
                    write_fasta(seq_tupel[0],new_name,output_path)
                
                print("Done with: " + variant_file_name)
                variant_number += 1


bam_dir = Path(args.input)
candidates_path = os.path.join(args.input, "Results", "candidates.xlsx")
candidates_df = pd.DataFrame(pd.read_excel(candidates_path, engine='openpyxl'))
candidates_df = candidates_df[candidates_df['Run'].notna()]
build_consensus_for_all_files (candidates_df,bam_dir, args.test, args.ReferenceReplace)