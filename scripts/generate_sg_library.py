import os
import subprocess
import shutil
from itertools import repeat
import pandas as pd
import tqdm
from Bio import SeqIO
from multiprocessing.dummy import Pool as ThreadPool

#paths are anchored to this script's location, so they work from any directory
#the repo layout assumed here is: scripts/, data/, run/, chopchop/, env_chopchop/, cna3_genome/
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

#CHANGE THESE DIRECTORIES AND SETTINGS
dir = REPO + "/run/"                                #working directory, semi-legacy but required, direct this somewhere harmless
chopCall_dir = REPO + "/scripts/chopCall.sh"        #bash wrapper for activating the venv for chopchop and evaluating input
args = REPO + "/chopchop/chopchop.py -G cna3 -o output -filterSelfCompMax 0 -scoringMethod DOENCH_2016 -Target "
input_file = REPO + "/data/CNA3_clean.genetable"    #inputs accepted as genetable format. only first 6 columns matter
output_file_name = "sgRNA_library.csv"                                         #name your output

#SETTINGS
class settings:
    def __init__(self):
        self.limit = 10             #HOW MANY TARGETS DO YOU WANT? (Takes the top #limit results)
        self.filter_A_G = False      #PICK ONLY GUIDES STARTING WITH A OR G? (for use with U6 promoter)
        self.filter_mm0 = True       #REMOVE ALL GUIDES THAT MIGHT HIT MULTIPLE GENES (default = True)
        self.filter_polT = True      #REMOVE GUIDES WITH TTTT HOMOPOLYMER STRETCHES?
        self.adjust_frame = True     #change the boundaries of the valid window?
        self.adjust_amt = .20        #put in a float for % to __REMOVE__ from the 3' end for the valid window
        self.use_coordinates = True  #set to true to use coordinates instead of default gene names
        self.print_fails = True      #print out failed records or nah?

#don't touch. variables for storage
class storage:
    def __init__(self):
        self.genetable = {}
        self.failed_records = []

def main(settings_):
    store.genetable = parse_genetable(input_file)
    df = chop(settings_, store)
    if settings_.print_fails:
        print('the following records failed to run:')
        print(store.failed_records)
    output_file = dir + output_file_name
    df.to_csv(output_file)
    print('successful results saved to:', output_file)

def chop(settings_, store):
    global pbar
    chop_clean = []
    records = [str(key) for key in store.genetable.keys()]

    #multiprocessing block
    pool = ThreadPool()     #can designate # of threads here if desired, defaults to #cores otherwise
    pbar = tqdm.tqdm(total = len(records))
    results = pool.starmap(handle_chop, zip(records, repeat(settings_), repeat(store)))
    pool.close()
    pool.join()
    pbar.close()
    print("multiprocessing complete, parsing guides")
    for entry in results:
        try:
            temp = clean_output(entry, store.genetable, settings_)
            chop_clean += temp
            if len(temp) == 0:
                store.failed_records.append((entry[1], "results limited by guide choice settings"))
        except:
            store.failed_records.append((entry[1], "failed at parsing stage, reason unclear"))
    print("parsing complete")
    df = pd.DataFrame(columns= ['Rank', 'sequence', 'Genom_locat', 'Strand', 
                                'GC_cont', 'Self-comple', 'MM0', 'MM1', 'MM2', 'MM3', 'Efficiency', 'Name'], 
                                data = [row.split() for row in chop_clean])
    return df

#parse a genetable into dictionary with gene name as keys for gene coordinate values (start, end, strand, chromosome)
def parse_genetable(input_file):
    genetable = {}
    with open(input_file) as f:
        for line in f:
            temp = line.split()
            name = temp[0]
            if name != 'name':      #skip 1st line
                cds_start = int(temp[5])
                cds_end = int(temp[6])
                strand = str(temp[2])
                chromo = str(temp[1])
                genetable[name] = (cds_start, cds_end, strand, chromo)
    f.close()
    return genetable

#parse a genetable, but use the transcript positions instead of cds positions
def parse_genetable_tx():
    txtable = {}
    with open(input_file) as f:
        for line in f:
            temp = line.split()
            name = temp[0]
            if name != 'name':      #skip 1st line
                tx_start = int(temp[3])
                tx_end = int(temp[4])
                strand = str(temp[2])
                chromo = str(temp[1])
                txtable[name] = (tx_start, tx_end, strand, chromo)
    f.close()
    return txtable

#handle_chop method takes fasta entry, writes it to a temporary file, calls bash wrapper 
#to activate venv and run chopchop and then deletes the temp .fasta file on completion. 
#Formatted to allow usage with Pool/multithreading
def handle_chop(record, settings_, store):
    global pbar
    #chopchop likes to write a bunch of junk that it needs privately. this shunts it to its own folder
    cwd = dir + record
    os.mkdir(cwd)
    os.chdir(cwd)
    if settings_.use_coordinates == True:
        temp_string = (chopCall_dir, args + str(store.genetable[record][3]) + ":" 
        + str(store.genetable[record][0]) + "-" + str(store.genetable[record][1]))
    else: 
        temp_string = (chopCall_dir, args + record)

    #subprocess.run is marginally faster for some reason
    process = subprocess.Popen(temp_string, stdout=subprocess.PIPE, universal_newlines=True, cwd=cwd)
    output, error = process.communicate()
    #add error log for if error not null -> log error
    if error != None or len(output) == 0:
        store.failed_records.append((record, "failed at chopchop stage"))
    if len(output.splitlines()) <= 3:
        store.failed_records.append((record, 'limited number of guides available')) 
    shutil.rmtree(cwd)
    pbar.update(1)
    return (output, record)


#filters guide results per global settings
def clean_output(chop_out : tuple, genetable, set):
    clean_out = []
    temp_list = chop_out[0].splitlines()[1:]
    named_temp_list = []
    name = chop_out[1]
    strand = genetable[name][2]

    #chop off the \n at the end of each line, associate gene name with guides
    for line in temp_list:
        named_temp_list.append(line[:-2] + '\t' + name + '\n')

    #chop off some amount from the 3' end of the frame of interest
    if set.adjust_frame == True:
        length = genetable[name][1] - genetable[name][0] #python will round down
        offset = int(length * set.adjust_amt)
        if strand == '+':
            cds_start = genetable[name][0]
            cds_end = genetable[name][1] - offset
        elif strand == '-':
            cds_start = genetable[name][0] + offset
            cds_end = genetable[name][1]
        else:
            raise Exception('genetable strand error: how the heck did you get here?')
    else:
        cds_start = genetable[name][0]
        cds_end = genetable[name][1]

    #check that the guide break is actually within the CDS
    named_temp_list = run_filter_pos(named_temp_list, cds_start, cds_end)

    named_temp_list = run_filter_NN(named_temp_list)

    if set.filter_A_G == True:
        named_temp_list = run_filter_A_G(named_temp_list)

    if set.filter_mm0 == True:
        named_temp_list = run_filter_mm0(named_temp_list)

    if set.filter_polT == True:
        named_temp_list = run_filter_polT(named_temp_list)        

    #pick top num limit items
    for line in named_temp_list:
        clean_out.append(line)
        #results should already arranged from highest to low eff.
        if len(clean_out) >= set.limit:
            break
    return clean_out

#filter out guides with an "N" nucleotide from poor quality genomes
def run_filter_NN(temp_list):
    filter_out = []
    for line in temp_list:
        check = line.split(sep = '\t')
        if 'N' not in check[1]:
            filter_out.append(line)
    return filter_out

#filter out all guides with cut coordinates outside of permitted region
def run_filter_pos(temp_list, cds_start, cds_end):
    filter_out = []
    for line in temp_list:
        check = line.split(sep = '\t')
        breakpt = get_breakpt(check)
        if breakpt > cds_start and breakpt < cds_end:
            filter_out.append(line)
    return filter_out

#return an integer value reflecting precise coordinates for a predicted cut
def get_breakpt(check):
    coord = int(check[2].split(sep = ':', maxsplit=2)[1])
    #important! this assumes coordinates were provided on a 1-index basis!
    if check[3] == '-':
        breakpt = coord + 6
    elif check[3] == '+':
        breakpt = coord + 17
    else:
        raise Exception('sg_table strand error: check your genetable for invalid characters')
    return breakpt

#remove guides with a T homopolymer
def run_filter_polT(temp_list):
    filter_out = []
    for line in temp_list:
        check = line.split(sep = '\t')
        if 'TTTT' not in check[1]:
            filter_out.append(line)
    return filter_out

#remove guides if there are any predicted targets at hamming distance 0
def run_filter_mm0(temp_list):
    filter_out = []
    for line in temp_list:
        check = line.split(sep = '\t')
        if check[6] == '0':
            filter_out.append(line)
    return filter_out

def run_filter_A_G(temp_list):
    filter_out = []
    #because chopchop cannot take A/G as input, top hits for either A or G starting NT can be filtered here
    for line in temp_list:
        check = line.split(sep = '\t')
        if check[1][0] == 'A' or check[1][0] == 'G':
            filter_out.append(line)
    return filter_out

if __name__== '__main__':
    settings_ = settings()
    store = storage()
    main(settings_)
