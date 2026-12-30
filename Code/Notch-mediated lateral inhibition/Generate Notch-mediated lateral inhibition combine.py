import numpy as np
import glob
import os
import argparse

def main(folder_path):
    # List of file name types
    name_types = ['model_outputs']

    # Specify the folder path where your files are located
    #folder_path = r'C:\UCL Research\python\Notch-mediated lateral inhibition'

    for name_type in name_types:
        # Get a list of files with the same name type in the specified folder
        files = glob.glob(os.path.join(folder_path, f'{name_type}_*.npy'))

        # Initialize an empty list to store data
        combined_data = []

        # Load and concatenate data from each file
        for file in files:
            # Explicitly set allow_pickle=True
            data = np.load(file, allow_pickle=True)
            if len(data.flatten()) > 0:
                combined_data.append(data)

        # Concatenate the data along the appropriate axis (adjust axis based on your data shape)
        combined_data = np.concatenate(combined_data, axis=0)

        # Save the combined data to a single file in the specified folder
        combined_file_path = os.path.join(folder_path, f'{name_type}_combined.npy')
        np.save(combined_file_path, combined_data)

##################################################################################################################################################################
# python "Generate Notch-mediated lateral inhibition combine.py" --dir "C:/UCL Research/python/Notch-mediated lateral inhibition_complete.ini"
##################################################################################################################################################################
if __name__ == '__main__':
    parser = argparse.ArgumentParser(add_help=True)
    parser.add_argument('--dir', type=str, action='store', default=1, dest='dir')
    args = parser.parse_args()

    main(args.dir)
