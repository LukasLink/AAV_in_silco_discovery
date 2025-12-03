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

def read_VCF_file_to_lines(file_path):    
      
    with open(file_path, 'r') as file:

        lines = file.readlines()        
            
    return lines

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

def write_Rep_Cap_NT_to_fasta (fasta_file_path,write = True):
    sequence = "".join(turn_fasta_into_list(fasta_file_path))
    Rep_Cap_file_path = fasta_file_path.replace(".fa","_Rep_Cap.fa")
    #old deprecated version from before get_header was a thing
    #name_split = list(fasta_file_path.split("/"))
    #name = name_split[len(name_split)-1].replace(".fa","")
    name = get_header(fasta_file_path)[0].split(",")
    name = name[0] + "," + name[1]
    Cap_name = ">Cap-Protein-Sequence-" + name +"\n"
    Rep_name = ">Rep-Protein-Sequence-" + name +"\n"
    Rep_Cap = find_Rep_Cap(sequence)
    Cap = Rep_Cap[1]
    Rep = Rep_Cap[0]
    Cap_NT_sequence = Seq(sequence[Cap[0]:Cap[1]+1])
    Rep_NT_sequence = Seq(sequence[Rep[0]:Rep[1]+1])
    
    new_lines = []
    new_lines.append(Rep_name)
    line_break_counter = 0
    new_line = ""
    for index in range(len(Rep_NT_sequence)):
        if line_break_counter >= 69:
            new_line += Rep_NT_sequence[index] + "\n"
            new_lines.append(new_line)
            line_break_counter = 0
            new_line = ""
            
        else:
            new_line += Rep_NT_sequence[index]
            line_break_counter += 1
    if new_line != "":
        new_line += "\n"
        new_lines.append(new_line)
            
    new_lines.append(Cap_name)
    line_break_counter = 0
    new_line = ""
    for index in range(len(Cap_NT_sequence)):
        if line_break_counter >= 69:
            new_line += Cap_NT_sequence[index] + "\n"
            new_lines.append(new_line)
            line_break_counter = 0
            new_line = ""
            
        else:
            new_line += Cap_NT_sequence[index]
            line_break_counter += 1
    if new_line != "":        
        new_line += "\n"
        new_lines.append(new_line)
            
    if write == True:        
        with open(Rep_Cap_file_path, "w") as file:
            for line in new_lines:
                file.write(line)
    return new_lines

def write_Rep_Cap_to_fasta (fasta_file_path,file_ending, write = True):
    sequence = "".join(turn_fasta_into_list(fasta_file_path))
    Rep_Cap_file_path = fasta_file_path.replace(".fa",file_ending)
    #old deprecated version from before get_header was a thing
    #name_split = list(fasta_file_path.split("/"))
    #name = name_split[len(name_split)-1].replace(".fa","")
    name = get_header(fasta_file_path)[0].split(",")
    name = name[0] + "," + name[1]
    Cap_name = ">Cap-Protein-Sequence-" + name +"\n"
    Rep_name = ">Rep-Protein-Sequence-" + name +"\n"
    Rep_Cap = find_Rep_Cap(sequence)
    Cap = Rep_Cap[1]
    Rep = Rep_Cap[0]
    Cap_NT_sequence = Seq(sequence[Cap[0]:Cap[1]+1])
    Rep_NT_sequence = Seq(sequence[Rep[0]:Rep[1]+1])
    Cap_Prot_sequence = Cap_NT_sequence.translate()
    Rep_Prot_sequence = Rep_NT_sequence.translate()
    
    new_lines = []
    new_lines.append(Rep_name)
    line_break_counter = 0
    new_line = ""
    for index in range(len(Rep_Prot_sequence)):
        if line_break_counter >= 69:
            new_line += Rep_Prot_sequence[index] + "\n"
            new_lines.append(new_line)
            line_break_counter = 0
            new_line = ""
            
        else:
            new_line += Rep_Prot_sequence[index]
            line_break_counter += 1
    if new_line != "":
        new_line += "\n"
        new_lines.append(new_line)
            
    new_lines.append(Cap_name)
    line_break_counter = 0
    new_line = ""
    for index in range(len(Cap_Prot_sequence)):
        if line_break_counter >= 69:
            new_line += Cap_Prot_sequence[index] + "\n"
            new_lines.append(new_line)
            line_break_counter = 0
            new_line = ""
            
        else:
            new_line += Cap_Prot_sequence[index]
            line_break_counter += 1
    if new_line != "":        
        new_line += "\n"
        new_lines.append(new_line)
            
    if write == True:        
        with open(Rep_Cap_file_path, "w") as file:
            for line in new_lines:
                file.write(line)
    return new_lines

def run_write_rep_cap_to_fasta (candidates_df,bam_dir, is_test):
    runs_list = candidates_df["Run"].tolist()
    references_list = candidates_df["Reference"].tolist()

    Prot_output_path = os.path.join(bam_dir, "Results","all_Rep_Cap.fa")
    NT_output_path = os.path.join(bam_dir, "Results","all_Rep_Cap_NT.fa")
    NT_RR_output_path = os.path.join(bam_dir, "Results","all_Rep_Cap_NT_RefReplc.fa")
    variant_file_name_pattern = "*_Variant.fa"
    ref_replc_var_name_pattern = "*_RefReplc.fa"
    new_Rep_Cap_prot_lines = []
    new_Rep_Cap_NT_lines = []
    new_Rep_Cap_NT_RR_lines = []

    index = 1
    for run, reference in zip(runs_list,references_list):

        #test case
        if is_test and index > 3:
            continue
        index += 1

        folder_path = os.path.join(bam_dir, run) 
        os.chdir(folder_path) 
        variant_files = glob.glob(variant_file_name_pattern)
        ref_replc_var_files = glob.glob(ref_replc_var_name_pattern)

        for ref_replc_var_file in ref_replc_var_files:
            reference_search = re.findall(reference, ref_replc_var_file)
            if len(reference_search) > 0:
                ref_replc_var_file_path =os.path.join(folder_path,ref_replc_var_file)
            else:
                ref_replc_var_file_path = []

            if ref_replc_var_file_path != []:
                temp_new_Rep_Cap_prot_lines = write_Rep_Cap_to_fasta(ref_replc_var_file_path,"_Rep_Cap.fa")
                for temp_line in temp_new_Rep_Cap_prot_lines:
                    new_Rep_Cap_prot_lines.append(temp_line)
                
                temp_new_Rep_Cap_NT_RR_lines = write_Rep_Cap_NT_to_fasta(ref_replc_var_file_path,"_Rep_Cap_NT.fa")
                for temp_line in temp_new_Rep_Cap_NT_RR_lines:
                    new_Rep_Cap_NT_RR_lines.append(temp_line)
        for variant_file in variant_files:
            reference_search = re.findall(reference, variant_file)
            if len(reference_search) > 0:
                variant_file_path =os.path.join(folder_path,variant_file)
            else:
                variant_file_path = []

            if variant_file_path != []:
                temp_new_Rep_Cap_NT_lines = write_Rep_Cap_NT_to_fasta(variant_file_path,"_Rep_Cap_NT_RR.fa")
                for temp_line in temp_new_Rep_Cap_NT_lines:
                    new_Rep_Cap_NT_lines.append(temp_line)  

    with open(Prot_output_path, "w") as file:
        for line in new_Rep_Cap_prot_lines:
            file.write(line)
    with open(NT_output_path, "w") as file:
        for line in new_Rep_Cap_NT_lines:
            file.write(line)
    with open(NT_RR_output_path, "w") as file:
        for line in new_Rep_Cap_NT_RR_lines:
            file.write(line)

def append_file_to_list (file_path,lis):
    new_lines = read_VCF_file_to_lines(file_path)
    for line in new_lines:
        if line != "\n":
            lis.append(line)
    return lis

def get_coresponding_file(variant_file,vcf_file_list):
    searched_name = variant_file.replace(".fa","")
    for vcf_file in vcf_file_list:
        search = re.findall(searched_name, vcf_file)
        if len(search) > 0:
            output = vcf_file
    return output    

def combine_fastas(candidates_df, bam_dir, is_test):
    runs_list = candidates_df["Run"].tolist()
    references_list = candidates_df["Reference"].tolist()
    
    variant_file_name_pattern = "*_Variant.fa"
    ref_replc_var_name_pattern = "*_RefReplc.fa"

    ouput_folder = os.path.join(bam_dir, "Results")
    Variants_output_path = os.path.join(ouput_folder, "all_Variants.fa")
    RefReplc_Variants_output_path = os.path.join(ouput_folder, "all_Variants_RefReplc.fa")
    
    Variant_lines =[]
    RefReplc_Variant_lines = []
    done_reference_list = []
    index = 1
    for run, reference in zip(runs_list,references_list):
        
        #test case
        if is_test and index > 3:
            continue
        index += 1

        folder_path =os.path.join(bam_dir, run)
        os.chdir(folder_path) 
        variant_files = glob.glob(variant_file_name_pattern)
        ref_replc_var_files = glob.glob(ref_replc_var_name_pattern)
        reference_file_name = reference + ".fa"
        reference_file_path = os.path.join(folder_path, reference_file_name)
        if reference in done_reference_list:
            a = 0
        else:             
            Variant_lines = append_file_to_list(reference_file_path,Variant_lines)
            RefReplc_Variant_lines = append_file_to_list(reference_file_path,RefReplc_Variant_lines)
            done_reference_list.append(reference)

        for variant_file in variant_files:
            reference_search = re.findall(reference, variant_file)
            if len(reference_search) > 0:
                variant_file_path = os.path.join(folder_path, variant_file)
            else:
                variant_file_path = []

            if variant_file_path != []:

                ref_replc_var_file = get_coresponding_file(variant_file,ref_replc_var_files)
                ref_replc_var_file_path =os.path.join(folder_path, ref_replc_var_file)

                variant_seq = "".join(turn_fasta_into_list(variant_file_path))
                ref_replc_seq = "".join(turn_fasta_into_list(ref_replc_var_file_path))
                Rep_cap = find_Rep_Cap(ref_replc_seq)
                Cap = Rep_cap[1]
                
                Variant_lines = append_file_to_list(variant_file_path,Variant_lines)
                RefReplc_Variant_lines = append_file_to_list(ref_replc_var_file_path,RefReplc_Variant_lines)
            
                
                
    with open(Variants_output_path, 'w') as file:
            for line in Variant_lines:
                file.write(line)
    with open(RefReplc_Variants_output_path, 'w') as file:
            for line in RefReplc_Variant_lines:
                file.write(line)

bam_dir = Path(args.input)
candidates_path = os.path.join(args.input, "Results", "candidates.xlsx")
candidates_df = pd.DataFrame(pd.read_excel(candidates_path, engine='openpyxl'))
candidates_df = candidates_df[candidates_df['Run'].notna()]

run_write_rep_cap_to_fasta (candidates_df,bam_dir, args.test)
combine_fastas(candidates_df, bam_dir, args.test)