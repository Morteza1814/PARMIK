# import sys
# import matplotlib.pyplot as plt
# import numpy as np
# from matplotlib.ticker import FuncFormatter

# def plot_stacked_bar_chart(input_file, output_image):
#     # Read the file and process data
#     labels = []
#     parmik_vs_bwa = []
#     parmik_vs_blast = []

#     with open(input_file, 'r') as file:
#         for line in file:
#             parts = line.strip().split()
#             label = ' '.join(parts[:-2]).strip('"')
#             parmik_bwa_value = int(parts[-2])
#             parmik_blast_value = int(parts[-1])

#             labels.append(label)
#             parmik_vs_bwa.append(parmik_bwa_value)
#             parmik_vs_blast.append(parmik_blast_value)

#     # Convert lists to numpy arrays for plotting
#     labels = np.array(labels)
#     parmik_vs_bwa = np.array(parmik_vs_bwa)
#     parmik_vs_blast = np.array(parmik_vs_blast)

#     sum_parmik_vs_bwa = parmik_vs_bwa.sum()
#     sum_parmik_vs_blast = parmik_vs_blast.sum()

#     ind = np.arange(2)  # two groups

#     # Create the figure and axes
#     fig, ax = plt.subplots(figsize=(10, 6))

#     # Colors for each stacked part
#     cmap = plt.get_cmap('tab20_r')
#     colors = [cmap(i) for i in np.linspace(0, 1, len(labels))]

#     # Plot the bars
#     bottom_bwa = np.zeros(1)
#     bottom_blast = np.zeros(1)

#     bars = []
#     for i in range(len(labels)):
#         bar1 = ax.bar(ind[0], parmik_vs_bwa[i], width=0.15, bottom=bottom_bwa, label=labels[i], color=colors[i])
#         bar2 = ax.bar(ind[1], parmik_vs_blast[i], width=0.15, bottom=bottom_blast, color=colors[i])
#         bars.append(bar1)
#         bottom_bwa += parmik_vs_bwa[i]
#         bottom_blast += parmik_vs_blast[i]


#     ax.tick_params(axis='y', labelsize=16)  # Increase font size of y-tick labels
#     ax.set_ylabel('No. of Queries', fontsize=22)
#     # ax.set_title('Comparison of PARMIK vs BWA and PARMIK vs BLAST')
#     ax.set_xticks(ind)
#     ax.set_xticklabels(['PARMIK vs. BWA', 'PARMIK vs. BLAST'], fontsize=18)

#     # Formatter for y-ticks to display in kilo format
#     ax.yaxis.set_major_formatter(FuncFormatter(lambda x, pos: f'{int(x/1000)}K' if x >= 1000 else f'{int(x)}'))

#     reversed_labels = labels[::-1]
#     reversed_bars = bars[::-1]
#     # Add legend
#     ax.legend([bar[0] for bar in reversed_bars], reversed_labels, fontsize=16, loc='upper center')

#     # Save the figure
#     plt.tight_layout()
#     plt.savefig(output_image, bbox_inches='tight')
#     plt.close()

# if __name__ == "__main__":
#     if len(sys.argv) != 3:
#         print("Usage: python script.py <input_file> <output_image>")
#         sys.exit(1)

#     input_file = sys.argv[1]
#     output_image = sys.argv[2]

#     plot_stacked_bar_chart(input_file, output_image)


import sys
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FuncFormatter

def plot_stacked_bar_chart(input_file, output_image, *, tools=("BWA", "BLAST", "Bowtie"),
                           legend_location="best", legend_anchor=None, legend_columns=1, y_max=None):
    labels = []
    counts = []

    with open(input_file, 'r') as file:
        for line in file:
            label, *values = line.rsplit(None, len(tools))
            labels.append(label.strip().strip('"'))
            counts.append([int(value) for value in values])

    ind = np.arange(len(tools))

    fig, ax = plt.subplots(figsize=(12, 6))

    cmap = plt.get_cmap('tab20_r')
    colors = [cmap(i) for i in np.linspace(0, 1, len(labels))]

    bottom = np.zeros(len(tools))

    bars = []
    for label, values, color in zip(labels, counts, colors):
        bars.append(ax.bar(ind, values, width=0.18, bottom=bottom, label=label, color=color))
        bottom += values

    ax.tick_params(axis='y', labelsize=16)
    if y_max is not None:
        ax.set_ylim(0, y_max)
    ax.set_ylabel('No. of Queries', fontsize=22)
    ax.set_xticks(ind)
    ax.set_xticklabels([f'PARMIK vs. {tool}' for tool in tools], fontsize=18)
    ax.yaxis.set_major_formatter(FuncFormatter(lambda x, pos: f'{int(x/1000)}K' if x >= 1000 else f'{int(x)}'))

    reversed_labels = labels[::-1]
    reversed_bars = bars[::-1]
    ax.legend([bar[0] for bar in reversed_bars], reversed_labels, fontsize=16, loc=legend_location,
              bbox_to_anchor=legend_anchor, ncol=legend_columns)

    plt.tight_layout()
    plt.savefig(output_image, bbox_inches='tight')
    plt.close()

if __name__ == "__main__":
    if len(sys.argv) != 3:
        print("Usage: python script.py <input_file> <output_image>")
        sys.exit(1)

    input_file = sys.argv[1]
    output_image = sys.argv[2]

    plot_stacked_bar_chart(input_file, output_image)
