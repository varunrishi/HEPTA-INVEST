import numpy as np
import re

def extract_singlet_charges(filename):
    singlet_charges = []
    capture = False
    singlet_found = False
  
    with open(filename, 'r') as file:
        for line in file:
            if "Singlet 1 :" in line:
                singlet_found = True
            elif singlet_found and "Mulliken Population Analysis" in line:
                capture = True
                # Skip lines until we find the one with "Del q"
                while "Del q" not in next(file, ""):
                    pass
                next(file)  # Skip the dashed line
                continue
            
            if capture:
                # Match any line that starts with a number and ends with a floating point number
                match = re.search(r'^\s*\d+.*?([-]?\d+\.\d+)\s*$', line.strip())
                if match:
                    charge = float(match.group(1))
                    singlet_charges.append(charge)
                elif line.strip() == "" or "---" in line:  # End of the charges section
                    break


    return np.array(singlet_charges)

def extract_triplet_charges(filename):
    triplet_charges = []
    capture = False

    with open(filename, 'r') as file:
        for line in file:
            if "Triplet 1 :" in line:
                capture = False  # Reset capture flag
            elif "Mulliken Population Analysis" in line:
                capture = True
                # Skip lines until we find the one with "Del q"
                while "Del q" not in next(file, ""):
                    pass
                next(file)  # Skip the dashed line
                continue
            
            if capture:
                # Match any line that starts with a number and ends with a floating point number
                match = re.search(r'^\s*\d+.*?([-]?\d+\.\d+)\s*$', line.strip())
                if match:
                    charge = float(match.group(1))
                    triplet_charges.append(charge)
                elif line.strip() == "" or "---" in line:  # End of the charges section
                    break

    return np.array(triplet_charges)



def main():

    # Parse arguments
    #settings = parse_arguments(args)

    # As default, load the extension as format
    # Usage
    filename = 'test.out'  # Replace with your Q-Chem output file name
    charges_s1 = extract_singlet_charges(filename)
    charges_t1 = extract_triplet_charges(filename)
    
    #print("Extracted charges from the last occurrence:")
    for i in range(len(charges_s1)):
        print(charges_s1[i])
    #print(f"Number of charges extracted: {len(charges)}")
    #print("S1", charges_s1)
    #print("T1", charges_t1)

    return np.array(charges_s1, dtype=float)



if __name__ == "__main__":
    main()  # pragma: no cover
