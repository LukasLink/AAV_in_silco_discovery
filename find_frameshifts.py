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
class InputError(Error):
    """Raised by faulty user input"""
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
args = parser.parse_args()


def check_ins_del_sums (dataframe, prot_coding_tupel):
    pos_list = dataframe["POS"].tolist()
    ref_list = dataframe["REF"].tolist()
    alt_list = dataframe["ALT"].tolist()
    
    del_ins_sum = 0
    shift_counts = 0
    suspicous_list = []
    next_memory = True
    for pos, ref, alt in zip(pos_list,ref_list,alt_list):
        #if True:
        if prot_coding_tupel[0] <= int(pos) <= prot_coding_tupel[1]:
            if len(ref) != len(alt):
                shift_counts += 1
                del_ins_sum += len(alt) - len(ref)
                
            if next_memory == True:
                memory = pos
                next_memory = False                    

            if del_ins_sum%3 != 0:
                is_suspicous = True
            else:
                is_suspicous = False
                next_memory = True

            if is_suspicous and (int(pos)-int(memory)) >= 100:
                #if suspicous_list[len(suspicous_list)-1] != memory:
                    suspicous_list.append(memory)
                    
    if del_ins_sum%3 == 0:
        div_3 = "OK"
    else:
        div_3 = "Frame_shift"
        
    suspicous_list = list(dict.fromkeys(suspicous_list))
    return (del_ins_sum,div_3,shift_counts,suspicous_list)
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

def run_for_all (candidates_df, bam_dir, is_test):
    runs_list = candidates_df["Run"].tolist()
    references_list = candidates_df["Reference"].tolist()
    vcf_file_name_pattern = "*_Variant.vcf"

    index = 1
    for run, reference in zip(runs_list, references_list):

        #test condition
        if index > 3 and is_test:
            continue
        index += 1    

        folder_path = os.path.join(bam_dir,run) 
        os.chdir(folder_path) 
        vcf_files= glob.glob(vcf_file_name_pattern)  
        
        for vcf_file in vcf_files:
            reference_search = re.findall(reference, vcf_file)
            if len(reference_search) > 0:
                vcf_file_path = os.path.join(folder_path,vcf_file)
            else:
                vcf_file_path = []
                
            if vcf_file_path != []:
                annotation_files = glob.glob("*.gff")
                for annotation_file in annotation_files:
                    reference_search = re.findall(reference, annotation_file)
                    if len(reference_search) > 0:
                        annotation_file_path = os.path.join(folder_path,annotation_file)
                    else:
                        annotation_file_path = []
                        
                    if annotation_file_path != []:    
                        data_df = turn_lines_into_df(read_VCF_file_to_lines(vcf_file_path))
                        print(vcf_file)
                        prot_coding_tupel = get_prot_coding_region(annotation_file_path)
                        print(check_ins_del_sums(data_df, prot_coding_tupel))
        print("")

bam_dir = Path(args.input)
candidates_path = os.path.join(args.input, "Results", "candidates.xlsx")
candidates_df = pd.DataFrame(pd.read_excel(candidates_path, engine='openpyxl'))
candidates_df = candidates_df[candidates_df['Run'].notna()]
print("Outputformat:")
print("Header: Run_Refrence_Variant.vcf")
print("Data: (# of ins/del which didn't cancel out, 'Frame_shift' or 'OK', # of total ins/dels, [positions which may have caused frameshift])")
run_for_all(candidates_df, bam_dir, args.test)