import numpy as np
import matplotlib.pyplot as plt
import gzip
import io
import numpy as np
from numba import jit
from io import BytesIO
from PIL import Image
import networkx as nx
import itertools
import numpy as np
import argparse
import random
import configparser
import os

@jit(nopython=True)
def f2(X, ba: np.ndarray, grid_size=25, n_iterations=10, lb=3):

    # Define the objective function
    def roll_array(arr, shift, axis):
        if axis == 0:
            return np.concatenate((arr[-shift:], arr[:-shift]), axis=0)
        else:
            return np.concatenate((arr[:,-shift:], arr[:,:-shift]), axis=1)

        from numba import jit

    def discretize_array(arr, lb):
        factor = 10 ** lb
        for i in range(arr.shape[0]):
            for j in range(arr.shape[1]):
                arr[i, j] = round(arr[i, j] * factor) / factor
        return arr

    dx, dt, A_0, k_e, d_e, e_e, n_e, a_e, k_n, d_c, k_d, e_d, a_d, e_a = X

    E = np.zeros((grid_size, grid_size))
    N = np.zeros((grid_size, grid_size))
    D = np.zeros((grid_size, grid_size))
    A = np.zeros((grid_size, grid_size))

    A[:,:3] = np.array([0.90, 0.31, 0.02])
    E[:,:3] = np.array([0.054, 0.021, 0.0016])
    D[:,:3] = np.array([0.062, 0.021, 0.0013])

    dtt = 0.01
    for _ in range(n_iterations):
        E_lap = d_e * (roll_array(E, 1, 0) + roll_array(E, -1, 0) + roll_array(E, 1, 1) + roll_array(E, -1, 1) - 4*E) / dx**2
        D_neigh = D[:-2, 1:-1] + D[2:, 1:-1] + D[1:-1, :-2] + D[1:-1, 2:]

        E_new = E[1:-1, 1:-1] + dtt * (ba[0]*E_lap[1:-1, 1:-1] - k_e*E[1:-1, 1:-1] +
        ba[1]*e_e*E[1:-1, 1:-1] + ba[2]*n_e*N[1:-1, 1:-1] + ba[3]*a_e*A[1:-1, 1:-1]*(A_0 - A[1:-1, 1:-1]))
        N_new = N[1:-1, 1:-1] + dtt * (-k_n * N[1:-1, 1:-1] + ba[4]*dt * D_neigh - ba[5]*d_c * D[1:-1, 1:-1])
        D_new = D[1:-1, 1:-1] + dtt * (-k_d*D[1:-1, 1:-1] + ba[6]*e_d*E[1:-1, 1:-1] + ba[7]*a_d*A[1:-1, 1:-1]*(A_0 - A[1:-1, 1:-1]))
        A_new = A[1:-1, 1:-1] + dtt * (ba[8]*e_a * (A_0 - A[1:-1, 1:-1]) * np.maximum(E[1:-1, 1:-1] - N[1:-1, 1:-1], 0))

        theta = np.random.normal(0, 1, (grid_size-2, grid_size-2))
        E_new += 0.1 * (E_new - E[1:-1, 1:-1]) * theta
        theta = np.random.normal(0, 1, (grid_size-2, grid_size-2))
        N_new += 0.1 * (N_new - N[1:-1, 1:-1]) * theta
        theta = np.random.normal(0, 1, (grid_size-2, grid_size-2))
        D_new += 0.1 * (D_new - D[1:-1, 1:-1]) * theta
        theta = np.random.normal(0, 1, (grid_size-2, grid_size-2))
        A_new += 0.1 * (A_new - A[1:-1, 1:-1]) * theta

        if lb > 0:
            E_new = discretize_array(E_new, lb)
            N_new = discretize_array(N_new, lb)
            D_new = discretize_array(D_new, lb)
            A_new = discretize_array(A_new, lb)

        E[1:-1, 1:-1] = np.maximum(0, E_new)
        N[1:-1, 1:-1] = np.maximum(0, N_new)
        D[1:-1, 1:-1] = np.maximum(0, D_new)
        A[1:-1, 1:-1] = np.maximum(0, A_new)

    return [E, N, D, A]

def generate_parameters_for_subgraph(param_bins, param_ranges):
    # Determine the number of digits based on n_bins
    decimal_places = int(np.log10(param_bins))

    param_values = {}
    for key, (low, high) in param_ranges.items():
        # Compute the exact bin edges
        bin_edges = np.linspace(low, high, param_bins + 1)
        # Randomly choose a bin
        chosen_bin_index = np.random.choice(param_bins)
        # Set low and high to the chosen bin's edges
        bin_low, bin_high = bin_edges[chosen_bin_index], bin_edges[chosen_bin_index + 1]
        # Assign the generated value to the corresponding key
        param_values[key] = round(np.random.uniform(bin_low, bin_high), decimal_places)

    return param_values

#@jit(nopython=True)
def calculate_DCP(data):
    compress_ratio = 0
    compress_field = []

    for i in range(4):
        img = data[i]
        cmap = plt.get_cmap('jet')
        if (img.max() - img.min()) != 0:
            normalized_array = (img - img.min()) / (img.max() - img.min())
        elif img.max() != 0:
            normalized_array = (img - img.min()) / img.max()

        rgb_image = (cmap(normalized_array)[:, :, :3] * 255).astype(np.uint8)
        image = Image.fromarray(rgb_image)
        image_array = np.array(image)
        image_bytes = image_array.tobytes()
        compressed_buffer = io.BytesIO()
        with gzip.GzipFile(fileobj=compressed_buffer, mode="wb") as f:
            f.write(image_bytes)
        compressed_data = compressed_buffer.getvalue()
        original_size = len(image_bytes)
        compressed_size = len(compressed_data)
        compress_ratio = compressed_size/original_size
        compress_field.append(compress_ratio)

    return compress_field

#@jit(nopython=True)
def calculate_DNOS(data, n_bins):
    dnos_field = []

    for i in range(4):
        # Flatten the 2D array into a 1D array
        model_output_flat = np.asarray(data[i]).flatten()
        # Calculate the histogram of the flattened array
        hist, bin_edges = np.histogram(model_output_flat, bins=n_bins)
        # The DNOS is the number of bins that are not empty
        dnos_field.append(np.count_nonzero(hist))

    return dnos_field

#@jit(nopython=True)
def f2_with_accumulation(instance, ba_config, param_ranges, fixed_params, num_samples=100, param_bins=100, grid_size=25, n_iterations=10, lb=3, bin_size=1000, subsampling=10):
    # Define the ordered list of parameter keys
    parameter_sets_for_subgraphs = []
    # Define the ordered list of parameter keys
    parameter_keys = ['dx', 'dt', 'A_0', 'k_e', 'd_e', 'e_e', 'n_e', 'a_e', 'k_n', 'd_c', 'k_d', 'e_d', 'a_d', 'e_a']

    for k in range(num_samples):
        param_set = generate_parameters_for_subgraph(param_bins, param_ranges)
        parameter_sets_for_subgraphs.append(param_set)

    DCP_final = []
    DNOS_final = []

    counter = 0
    for n in range(subsampling):
        dcp_fields = []
        dnos_fields = []
        # Loop through each parameter set
        for params in parameter_sets_for_subgraphs:
            # Merge generated params with fixed_params
            merged_params = {**fixed_params, **params}
            # Sort the merged dictionary based on parameter_keys
            sorted_params = {k: merged_params[k] for k in parameter_keys if k in merged_params}
            # If you need to get the values as a list in the sorted order
            sorted_params_values = [sorted_params[k] for k in sorted_params]

            # Convert Python lists to Numba typed lists or NumPy arrays
            X_array = np.array(sorted_params_values, dtype=np.float64)  # Ensure all elements are the same type
            ba_array = np.array(ba_config, dtype=np.float64)  # Assuming 'ba' is a list you want to convert

            fields = f2(X_array, ba_array, grid_size, n_iterations, lb)

            dcp_fields.append(calculate_DCP(fields))
            dnos_fields.append(calculate_DNOS(fields,bin_size))

        # Apply np.histogram to each column with a fixed range of [0, 1]
        histograms = np.array([np.histogram(column, bins=bin_size)[0] for column in np.asarray(dcp_fields).T], dtype=object)
        # Count distinct entries (non-zero values) in each histogram
        DCP_final.append([np.count_nonzero(hist) for hist in histograms])
        DNOS_final.append(np.mean(np.asarray(dnos_fields),axis=0))
        #all_cprs.append([int(''.join(map(str, ba_config)), 2), dcp_fields])

    return np.mean(DCP_final,axis=0), np.mean(DNOS_final,axis=0)#, param_field, all_cprs

def read_configuration(config_file):
    config = configparser.ConfigParser()
    config.optionxform = str  # Preserve capitalized letters
    config.read(config_file)

    param_ranges = {}
    fixed_params = {}

    # Read parameter ranges
    for key, value in config['ParameterRanges'].items():
        param_ranges[key] = [float(val.strip()) for val in value.split(',')]

    # Read fixed parameters
    for key, value in config['FixedParameters'].items():
        fixed_params[key] = float(value)

    return param_ranges, fixed_params

def main(num_instances, instance, num_samples, num_iter, grid_size, param_bins, state_bins, config_file, param_ranges, fixed_params):
    subsampling = 1
    lb = 0

    ba_array = []
    for i in range(1,2**9):
        bin_arr = np.array(list(np.binary_repr(i).zfill(9))).astype(np.int8)
        ba_array.append(bin_arr)

    # Run the function for each ba configuration
    model_outputs = []
    param_outputs = []
    cpr_outputs = []

    m = num_instances  # Number of pieces
    i = instance-1  # Index of the chunk you want (0-based index)
    # Calculate the chunk size and remainder
    chunk_size, remainder = divmod(len(ba_array), m)
    # Calculate the start and end indices of the i-th chunk
    start_index = i * chunk_size + min(i, remainder)
    end_index = start_index + chunk_size + (1 if i < remainder else 0)
    # Extract the i-th chunk
    ith_chunk = ba_array[start_index:end_index]

    for i, ba_config in enumerate(ith_chunk):
        DCP_values, DNOS_values= f2_with_accumulation(instance, ba_config, param_ranges, fixed_params, num_samples, param_bins,  grid_size, num_iter, lb, state_bins, subsampling)
        model_outputs.append([int(''.join(map(str, ba_config)), 2), DCP_values, DNOS_values])

    # Convert to a numpy array for consistency with the previous structure
    model_outputs_orig = model_outputs
    output_directory = rf"C:\UCL Research\python\Notch-mediated lateral inhibition_{config_file}"
    if not os.path.exists(output_directory):
        os.makedirs(output_directory)
    np.save(os.path.join(output_directory, f"model_outputs_{instance}.npy"), model_outputs)

###############################################################################################################################################################################################################
# python "Generate Notch-mediated lateral inhibition processor.py" --num_instances 12 --num_samples 1 --num_iter 2000 --grid_size 20 --param_bins 10 --state_bins 1000 --config_file "baseline2.ini"
###############################################################################################################################################################################################################
if __name__ == '__main__':
    parser = argparse.ArgumentParser(add_help=True)
    parser.add_argument('--num_instances', type=int, action='store', default=1, dest='num_instances')
    parser.add_argument('--instance', type=int, action='store', default=1, dest='instance')
    parser.add_argument('--num_samples', type=int, action='store', default=100, dest='num_samples')
    parser.add_argument('--num_iter', type=int, action='store', default=100, dest='num_iter')
    parser.add_argument('--grid_size', type=int, action='store', default=10, dest='grid_size')
    parser.add_argument('--param_bins', type=int, action='store', default=10, dest='param_bins')
    parser.add_argument('--state_bins', type=int, action='store', default=10, dest='state_bins')
    parser.add_argument('--config_file', type=str, action='store', default='config.ini', dest='config_file')

    args = parser.parse_args()
    param_ranges, fixed_params = read_configuration(args.config_file)
    main(args.num_instances, args.instance, args.num_samples, args.num_iter, args.grid_size, args.param_bins, args.state_bins, args.config_file, param_ranges, fixed_params)
