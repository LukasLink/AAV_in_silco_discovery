'''
Programm to scrape summaries from the serratus Nucleotid Explorer
This Programm requires a working installation of Selenium for Firefox
Input: 
    -s Alignment score (string) in the format: "-SLowerLimit:UpperLimit" 
        example: "-S75:95"
    -i Alignment Identity (string) in the format: "-ILowerLimit:UpperLimit"
        example: "-I50:90"
    -f Virus Family (string) 
        example: "Parvoviridae"
    -n Species Name (string):
        example: "Adeno-associated"
Output:
downloads all Summaries to Firefox standard download directory
After the download window opens, the programm requires you to tick the 
"use this setting for all future files of this type" box,
and then click "save file".
'''
#Necessary Imports
import requests
import numpy as np
from bs4 import BeautifulSoup
import pandas as pd
import re #for extracting strings in brackets
import pathlib
from pathlib import Path
import time
import openpyxl
import sys
import argparse

from selenium import webdriver
from selenium.webdriver.common import keys
from selenium.webdriver.edge.options import Options
from selenium.webdriver.support import expected_conditions as EC
from selenium.webdriver.support.ui import WebDriverWait
from selenium.webdriver.common.by import By
from selenium.common.exceptions import NoSuchElementException
from selenium.common.exceptions import StaleElementReferenceException

#New Exeptions
class Error(Exception):
    """Base class for other exceptions"""
    pass

class InputError(Error):
    def __init___(self,dErrorArguments):
        Exception.__init__(self,"my exception was raised with arguments {0}".format(dErrArguments))
        self.dErrorArguments = dErrorArguements

#Define The Argparser
parser = argparse.ArgumentParser()
parser.add_argument("-n", "--name", 
                    action ="store",
                    type=str ,
                    required=True, 
                    help="Name of the desired Species")
parser.add_argument("-s", "--score", 
                    action ="store",
                    type=str ,
                    required=True, 
                    help="Alignment Score range. max=100, min=0. example: 50-60 for a range of 50 to 60")
parser.add_argument("-i", "--identity", 
                    action ="store",
                    type=str ,
                    required=True, 
                    help="Alignment Identity range. max=100, min=75. example: 75-90 for a range of 50 to 60")
parser.add_argument("-f", "--family", 
                    action ="store",
                    type=str ,
                    required=True, 
                    help="Virus family for the Serratus server to search for")
parser.add_argument("-t", "--test", 
                    action ="store_true",
                    help="optional argument to stop the webscraper after 3 pages (30 runs)")

args = parser.parse_args()

#function for splitting the range limits into their float values
def make_range_limits (argument,lower_limit):
    try:
        argument_range = argument.split("-")
        argument_range = [int(x) for x in argument_range]
    except:
        raise InputError ("Incorrect Input :", argument)
    if len(argument_range) != 2:
        raise InputError ("Incorrect Input :", argument)
    if argument_range[0] >= argument_range[1]:
        raise InputError ("Wrong Order of ranges :", argument)
    if argument_range[1] > 100:
        raise InputError ("Range out of Bounds, max value = 100 :", argument)
    if argument_range[0] < lower_limit:
        raise InputError ("Range out of Bounds, min value = ",lower_limit," :", argument)
    return (argument_range[0],argument_range[1])

score_range = make_range_limits(args.score, lower_limit = 0)
identity_range = make_range_limits(args.identity, lower_limit = 75)
name = args.name
family = args.family
is_test = args.test

def get_run_list (soup):
    '''
    get all runs from a beautiful soup object
    and return them as a list. 
    '''
    runs = soup.find_all("g", class_="run")
    run_list = []
    for run in runs:
        run_id = run.find("title")
        run_id = str(run_id)
        run_id = re.findall(r'>(.*?)<', run_id, re.IGNORECASE)[0]
        run_list.append(run_id)
    return run_list

def check_if_correct_species (soup,species_name):
    '''
    checks if the input soup contains the correct species
    returns True if yes and False if not. 
    '''
    sequences = soup.find_all("g", class_="sequence")
    is_species = False
    for sequence in sequences:
        sequence_id = sequence.find("title")
        sequence_id = str(sequence_id)
        sequence_id = re.findall(r'>(.*?)<', sequence_id, re.IGNORECASE)[0]
        maybe_is_species = re.findall(species_name, sequence_id, re.IGNORECASE)
        if len(maybe_is_species) > 0:
            is_species = True
    return is_species

def get_number_of_pages (fire_soup):
    '''
    get the number of pages the search resulted in
    '''
    css_number_of_pages = "div.max-w-4xl:nth-child(1) > div:nth-child(2) > div:nth-child(1)"
    number_of_pages = fire_soup.select(css_number_of_pages)[0]
    number_of_pages = number_of_pages.text
    number_of_pages = re.findall(r'of(.*?)next', number_of_pages, re.IGNORECASE)[0]
    number_of_pages = int(number_of_pages)
    return number_of_pages

#construct the url from the given ranges:
url = ['https://www.serratus.io/explorer/nt?family=',
        family,
        "&identity=",
        str(identity_range[0]),
        "-",
        str(identity_range[1]),
        "&score=",
        str(score_range[0]),
        "-",
        str(score_range[1]),
        "#result"]
url = "".join(url)
print("Opening url: ",url)
print("Running in test mode? : ", is_test)

def search_all_pages (url,species_name, test_condition):
    '''
    Will itterate through all pages of the Serratus search and save all runs, which
    contain a reference to the given species name
    '''
    driver = webdriver.Firefox()#'/home/lukas/Documents/Bsc/Python/'
    driver.get(url)
    next_button_css = "div.max-w-4xl:nth-child(1) > div:nth-child(2) > div:nth-child(1) > button:nth-child(2)"
    AAV_runs = []
    safety_check_list = []
    WebDriverWait(driver, 20).until(EC.presence_of_element_located((By.CLASS_NAME,'run')))

    fire_soup = BeautifulSoup(driver.page_source, "html.parser") 

    number_of_pages = get_number_of_pages(fire_soup)
    WebDriverWait(driver, 10)

    test_counter = 0

    for number_of_current_page in range(1,number_of_pages+1):

        #test condition will stop the programm early 
        if test_counter >= 3 and test_condition: 
            continue
        test_counter += 1
        
        #if number_of_current_page >= 4: #Temporary break point so I don't run through everything every time
        #    break
        #necessary because website sometimes loads slowly, -> we wait until it is loaded    
        if number_of_current_page > 1:
            fire_soup = BeautifulSoup(driver.page_source, "html.parser") 
            page_run_list = get_run_list(fire_soup)
            waits = 0
            while page_run_list[0] == first_run_last_page:
                waits += 1
                if waits >= 60:
                    raise RuntimeError("Timeout while waiting for next page update")
                time.sleep(1)
                fire_soup = BeautifulSoup(driver.page_source, "html.parser") 
                page_run_list = get_run_list(fire_soup)
                
            first_run_last_page = page_run_list[0] #update our last run
        else:        
            fire_soup = BeautifulSoup(driver.page_source, "html.parser") 
            page_run_list = get_run_list(fire_soup)
            first_run_last_page = page_run_list[0]
        
        for page_run_number in range(len(page_run_list)):
            #X_path does not work for some reason, can't figure out why so we use CSS selector instead
            run_css ="g.run:nth-child(" + str(page_run_number+2) + ") > svg:nth-child(1) > g:nth-child(1) > rect:nth-child(4)"

            driver.find_element_by_css_selector(run_css).click()

            WebDriverWait(driver, 20).until(EC.presence_of_element_located((By.CLASS_NAME,'sequence')))
            fire_soup = BeautifulSoup(driver.page_source, "html.parser") 
            is_AVV = check_if_correct_species(fire_soup, species_name)
            if is_AVV == True:
                AAV_runs.append(page_run_list[page_run_number])
            safety_check_list.append(page_run_list[page_run_number])
        if number_of_current_page >= number_of_pages: #do not click next page if we are on the last page
            break
        else:
            driver.find_element_by_css_selector(next_button_css).click()
        next_button_css
    WebDriverWait(driver, 10)
    driver.quit()

    AAV_URL_list = []

    for AAV_run in AAV_runs:
        AAV_URL = "https://www.serratus.io/explorer/nt?run=" + str(AAV_run) 
        AAV_URL_list.append(AAV_URL)
        

    data = {"AAV_run":AAV_runs,
            "Corresponding_URL":AAV_URL_list}
        
    AAV_runs_df = pd.DataFrame(data)
    return AAV_runs_df

def download_summaries(url_list):
    download_summary_button_css = "button.bg-gray-100:nth-child(6)"
    driver = webdriver.Firefox()

    i = 0
    for URL in url_list:
        
        driver.get(URL)
        WebDriverWait(driver, 20).until(EC.presence_of_element_located((By.CSS_SELECTOR,download_summary_button_css)))
        driver.find_element_by_css_selector(download_summary_button_css).click()
        time.sleep(1)
        #give the browser time to download the summary file
        if i == 0:
            time.sleep(10)
        i += 1
    driver.quit()

url_df = search_all_pages(url, name, is_test)
url_list = url_df["Corresponding_URL"].tolist()
download_summaries(url_list)