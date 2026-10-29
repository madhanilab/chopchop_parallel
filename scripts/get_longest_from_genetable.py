import os

#paths are anchored to this script's location, so they work from any directory
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
input_file = REPO + "/data/CNA3.genetable"
output_file = REPO + "/data/CNA3_clean.genetable"

#global variables
genetable = {}

#iterate through the entire gene table, adding entries to the final dictionary one at a time
#if a gene name has "T" in the name, it may have multiple isoforms, send name to check_isoform

def main():
    with open(input_file) as f:
        first_line = f.readline()
        for line in f:
            temp = line.split()
            name = temp[0]
            if name != 'name':      #skip 1st line
                cds_start = int(temp[5])
                cds_end = int(temp[6])
                length = cds_end - cds_start
                if length != 0:     #remove all ncRNA
                    switch = check_isoform(name, length)
                    if switch[0] == 'add':
                        genetable[name] = (line, length)
                    elif switch[0] == 'replace':
                        genetable[name] = (line, length)
                        del genetable[switch[1]]
                    elif switch[0] == 'do nothing':
                        pass
    with open(output_file, 'w') as g:
        print(first_line, end = '', file = g)
        for key in genetable.keys():
            print(genetable[key][0], end='', file = g)
    f.close()
    g.close()

#take a name with a "T" in it, check if another version without the "T" is already in the dictionary
#if it's already in there, check which one is longer
#return value is: add, replace, or do nothing (3 integer values)
def check_isoform(name: str, curr_length):
    short_name = name.split('T', 1)[0]
    for key in genetable.keys():
        if key.startswith(short_name):
            old_length = genetable[key][1]
            if curr_length > old_length:
                return('replace', key)
            elif curr_length <= old_length:
                return('do nothing', None)
            else:
                raise Exception('this should not be possible')
    #if none of the keys starts with short_name:
    return('add', None) 


main()