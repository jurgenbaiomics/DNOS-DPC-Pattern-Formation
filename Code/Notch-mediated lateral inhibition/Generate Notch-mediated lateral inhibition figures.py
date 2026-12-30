import numpy as np
import matplotlib.pyplot as plt
import gzip
import io
from numba import jit
from io import BytesIO
from PIL import Image
import networkx as nx
import itertools
import shutil
import os
import random
from sklearn.cluster import KMeans
from yellowbrick.cluster import KElbowVisualizer
from matplotlib.legend import Legend


def create_bins(arr, precision):
    bins = np.around(10 ** precision * arr).astype(int)
    return bins

def create_samples(arr, precision):
    bins = create_bins(arr, precision)
    # Sort the data and keep track of original indices
    sorted_indices = np.argsort(bins)
    sorted_data = arr[sorted_indices]

    # Initialize variables to keep track of selected data and indices
    selected_data = []
    selected_indices = []
    current_bin = bins[sorted_indices[0]]
    count = 0

    pool = []
    # Iterate through the bins and select one number from each unique bin
    for i, (value, index) in enumerate(zip(sorted_data, sorted_indices)):
        pool.append([bins[index],index])

    # Create a dictionary to store entries for each unique value in the first column
    unique_entries = {}

    # Iterate through the original list and populate the dictionary
    for entry in pool:
        key = entry[0]
        if key not in unique_entries:
            unique_entries[key] = []
        unique_entries[key].append(entry)

    # Randomly select one entry from each unique key
    selected_entries = [random.choice(entries) for entries in unique_entries.values()]

    return selected_entries

# Define a function to display images in a tight square grid with color and no labels
def display_images(images):
    num_images = len(images)
    grid_size = int(np.ceil(np.sqrt(num_images)))
    num_rows = num_cols = grid_size

    fig, axes = plt.subplots(num_rows, num_cols, figsize=(8, 8))

    for i in range(num_rows):
        for j in range(num_cols):
            index = i * num_cols + j
            ax = axes[i, j]
            ax.axis('off')
            ax.set_xticks([])
            ax.set_yticks([])
            ax.set_xticklabels([])
            ax.set_yticklabels([])

            if index < num_images and not np.all(images[index] == 0):  # Check for empty images
                img = images[index]
                ax.imshow(img, cmap='jet')#, vmin=img.min(), vmax=img.max())

    plt.tight_layout()
    plt.subplots_adjust(wspace=0, hspace=0)  # Remove spacing between subplots
    plt.savefig(directory+"/results/Notch_lat_inh_clusters" + str(cluster) + "_" + str(field_name)+".png", dpi=300)


directory = r"C:\UCL Research\python/Notch-mediated lateral inhibition"

proper_names = ['E','N','D','A']

model_outputs = np.load(directory + "/model_outputs_complete_combined.npy",allow_pickle=True)
#model_outputs = np.load(r"C:\UCL Research\python/model_outputs_complete2.npy",allow_pickle=True)
model_outputs_orig = model_outputs

if not os.path.exists(directory+"/results/"):
    os.makedirs(directory+"/results/")
else:
    shutil.rmtree(directory+"/results/")
    os.makedirs(directory+"/results/")

for field_name in range(4):
    print("field " + str(field_name))
    # Extracting DCP, DNOS, and cluster indices from model_outputs
    DCP_values = [entry[1][field_name] for entry in model_outputs_orig]
    DNOS_values = [entry[2][field_name] for entry in model_outputs_orig]

    # Normalize DCP_values and DNOS_values
    if (max(DCP_values) - min(DCP_values)) > 0:
        DCP_values_norm = (np.array(DCP_values) - min(DCP_values)) / (max(DCP_values) - min(DCP_values))
    else:
        DCP_values_norm = (np.array(DCP_values) - min(DCP_values)) / max(DCP_values)

    if (max(DNOS_values) - min(DNOS_values)) > 0:
        DNOS_values_norm = (np.array(DNOS_values) - min(DNOS_values)) / (max(DNOS_values) - min(DNOS_values))
    else:
        DNOS_values_norm = (np.array(DNOS_values) - min(DNOS_values)) / max(DNOS_values)

    # Concatenate DCP and DNOS values for clustering
    data_for_clustering = np.column_stack((DCP_values_norm, DNOS_values_norm))

    # Use the KElbowVisualizer to find the optimal number of clusters
    model = KMeans()
    visualizer = KElbowVisualizer(model, k=(2,30), timings=True)
    visualizer.fit(data_for_clustering)
    #visualizer.show()  # Show the elbow plot

    optimal_clusters = visualizer.elbow_value_

    # Perform k-means clustering with the optimal number of clusters
    kmeans = KMeans(n_clusters=optimal_clusters)
    kmeans.fit(data_for_clustering)

    # Get the cluster labels
    labels = kmeans.labels_

    # Denormalize the cluster centers for plotting
    centers = kmeans.cluster_centers_
    centers_denormalized = np.column_stack((centers[:, 0] * (max(DCP_values_norm) - min(DCP_values_norm)) + min(DCP_values_norm),
                                            centers[:, 1] * (max(DNOS_values_norm) - min(DNOS_values_norm)) + min(DNOS_values_norm)))
    # Define a fixed set of colors for the clusters
    #cluster_colors = ['#FAEBD7','#FAEBD7','#FAEBD7','#FAEBD7','#FAEBD7','#FAEBD7','#FAEBD7']  # Add more colors if needed
    cluster_colors = ['#FF9999', '#66B2FF', '#99FF99', '#FFCC99', '#c2c2f0', '#ffb3e6', '#c2f0c2']  # Add more colors if needed

    # Create a new figure for the clustering scatter plot
    plt.figure(figsize=(10, 6))

    # Plot each cluster individually
    for cluster_label in range(optimal_clusters):
        cluster_indices = np.where(labels == cluster_label)[0]
        plt.scatter(DCP_values_norm[cluster_indices], DNOS_values_norm[cluster_indices],
                    color=cluster_colors[cluster_label % len(cluster_colors)], s=50, edgecolor='k', label=f'Region {cluster_label}')

    # Create a custom legend
    legend_handles = [plt.Line2D([0], [0], marker='o', color='w', markerfacecolor=color, markersize=10) for color in cluster_colors[:optimal_clusters]]
    legend_handles.append(plt.Line2D([0], [0], marker='o', color='w', markerfacecolor='red', markersize=10))  # Add the complete graph legend entry
    legend_labels = [f'Cluster {i}' for i in range(optimal_clusters)] + ['Complete Graph']
    legend = Legend(plt.gca(), legend_handles, legend_labels, title='Cluster ID', loc='upper right')

    # Plot the complete graph data point last, to ensure its color and size are not overwritten
    ind = np.where(model_outputs_orig[:, 0] == 511)[0].tolist()[0]
    plt.scatter(DCP_values_norm[ind], DNOS_values_norm[ind], color='red', s=200, edgecolor='k', label='Wild Type')
    # Plot the complete graph data point last, to ensure its color and size are not overwritten
    ind = np.where(model_outputs_orig[:, 0] == 487)[0].tolist()[0]
    plt.scatter(DCP_values_norm[ind], DNOS_values_norm[ind], color='darkgreen', s=200, marker='^', edgecolor='k', label='Notch Clone')
    # Plot the complete graph data point last, to ensure its color and size are not overwritten
    ind = np.where(model_outputs_orig[:, 0] == 287)[0].tolist()[0]
    plt.scatter(DCP_values_norm[ind], DNOS_values_norm[ind], color='darkblue', s=200, marker='^', edgecolor='k', label='EGF CLone')
    # Plot the complete graph data point last, to ensure its color and size are not overwritten
    ind = np.where(model_outputs_orig[:, 0] == 505)[0].tolist()[0]
    plt.scatter(DCP_values_norm[ind], DNOS_values_norm[ind], color='darkorange', s=200, marker='^', edgecolor='k', label='DI CLone')

    # Scatter plot for cluster centers
    plt.scatter(centers[:, 0], centers[:, 1], color='black', s=70, alpha=0.75)

    # Annotate the cluster centers
    for i, center in enumerate(centers_denormalized):
        plt.text(center[0], center[1], str(i), ha='center', va='center', fontweight='bold', color='white',
                 bbox=dict(facecolor='black', alpha=0.0))

    plt.xlabel('DCP (Normalized)')
    plt.ylabel('DNOS (Normalized)')
    plt.title(f'{proper_names[field_name]} Field')

    # Show the legend
    plt.legend()
    plt.savefig(directory+"/results/statespace"+str(proper_names[field_name])+".png", dpi=300)
