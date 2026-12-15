import os

import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matchms import SpectraProcessor
from matchms.importing import load_ms2_dataset
from matchms.similarity import ModifiedCosineHungarian


MIN_SCORE = 0.7
MIN_MATCHED_PEAKS = 6


def make_filtering_processor():
    return SpectraProcessor(
        filters=[
            "harmonize_missing_entries",
            ("require_minimum_number_of_peaks", {"n_required": 5}),
            ("select_by_relative_intensity", {"intensity_from": 0.05})
        ]
    )


def import_spectra(consensus_mgf, processor):
    """Return the spectra as written in the MGF and the filtered spectra used for scoring."""
    spectra_collection = load_ms2_dataset(consensus_mgf)
    report = processor.create_processing_report()
    filtered_collection = processor.process_collection(spectra_collection, processing_report=report)

    if filtered_collection is None or len(filtered_collection) == 0:
        raise ValueError(f"No spectra in '{consensus_mgf}' passed the filters "
                         f"(at least 5 peaks in the .mgf).")
    return spectra_collection, filtered_collection


def score_all_vs_all(filtered_collection,arg_dic):
    similarity = ModifiedCosineHungarian(
        tolerance=arg_dic["networking_mass_diff"],
        remove_precursor=True,
        noise_cutoff=None,
    )
    scoring = similarity.matrix(filtered_collection)
    return scoring["score"].to_array(), scoring["matches"].to_array()


def build_node_table(spectra_collection, filtered_collection):
    summed_intensity = {spectrum.get("title"): spectrum.intensities.sum() for spectrum in spectra_collection}
    nodes = pd.DataFrame(filtered_collection.metadata).reset_index(drop=True).reindex(
        columns=["title", "precursor_mz", "retention_time", "collision_energy", "merged_scans"]).copy()
    nodes["summed_intensity"] = nodes["title"].map(summed_intensity)
    nodes["log2_intensity"] = np.log2(nodes["summed_intensity"])
    nodes["ce_label"] = [ce_label(ce) for ce in nodes["collision_energy"]]
    return nodes


def ce_label(collision_energy):
    if pd.isna(collision_energy):
        return "CE unknown"
    return f"CE {float(collision_energy):g} eV"


def build_edge_table(nodes, score, matches):
    source, target = np.triu_indices(len(nodes), k=1)
    is_edge = (score[source, target] >= MIN_SCORE) & (matches[source, target] >= MIN_MATCHED_PEAKS)
    source, target = source[is_edge], target[is_edge]

    titles = nodes["title"].to_numpy()
    precursor_mz = nodes["precursor_mz"].to_numpy()
    edges = pd.DataFrame({
        "source": titles[source],
        "target": titles[target],
        "score": score[source, target],
        "matched_peaks": matches[source, target],
        "delta_mz": np.abs(precursor_mz[target] - precursor_mz[source]),
    })
    return edges.sort_values("score", ascending=False, ignore_index=True)


def build_graph(nodes, edges):
    graph = nx.Graph()
    for node in nodes.to_dict("records"):
        graph.add_node(node["title"], **node)
    for edge in edges.itertuples(index=False):
        graph.add_edge(edge.source, edge.target, score=edge.score,
                       matched_peaks=edge.matched_peaks, delta_mz=edge.delta_mz)
    return graph


def add_component_ids(nodes, graph):
    components = sorted(nx.connected_components(graph), key=len, reverse=True)
    component_by_title = {title: index for index, component in enumerate(components) for title in component}
    nodes["component"] = nodes["title"].map(component_by_title)
    return nodes


def node_positions(graph):
    """Spring layout for connected nodes, with singletons placed in a grid below them."""
    connected = [node for node in graph if graph.degree(node) > 0]
    singletons = [node for node in graph if graph.degree(node) == 0]

    positions = nx.spring_layout(graph.subgraph(connected), seed=42) if connected else {}

    n_columns = max(1, int(np.ceil(np.sqrt(len(singletons)))))
    spacing = 2 / max(n_columns - 1, 1)
    for index, node in enumerate(singletons):
        row, column = divmod(index, n_columns)
        positions[node] = np.array([-1 + column * spacing, -1.5 - row * spacing])
    return positions


def plot_network(graph, nodes, pdf_path):
    CE_MARKERS = ["o", "s", "^", "D", "v", "p", "P", "h", "H", "*", "<", ">"]

    positions = node_positions(graph)
    norm = plt.Normalize(nodes["log2_intensity"].min(), nodes["log2_intensity"].max())
    marker_by_ce = {label: CE_MARKERS[i % len(CE_MARKERS)] for i, label in enumerate(sorted(nodes["ce_label"].unique()))}

    fig, ax = plt.subplots(figsize=(12, 10))
    edge_widths = [1 + 3 * (graph.edges[edge]["score"] - MIN_SCORE) / (1 - MIN_SCORE) for edge in graph.edges]
    nx.draw_networkx_edges(graph, positions, width=edge_widths, edge_color="grey", alpha=0.6, ax=ax)

    for label, marker in marker_by_ce.items():
        ce_nodes = nodes[nodes["ce_label"] == label]
        nx.draw_networkx_nodes(
            graph, positions, nodelist=ce_nodes["title"].tolist(), node_shape=marker,
            node_color=ce_nodes["log2_intensity"].tolist(), cmap="viridis_r", vmin=norm.vmin, vmax=norm.vmax,
            node_size=300, edgecolors="black", linewidths=0.5, ax=ax,
        )
        nx.draw_networkx_edge_labels(graph, positions, edge_labels={edge: f"{graph.edges[edge]['score']:.2f}" for edge in graph.edges}, font_size=6, ax=ax)

    label_positions = {node: position - np.array([0, 0.07]) for node, position in positions.items()}
    labels = {row.title: f"{row.precursor_mz:.4f}\n{row.retention_time / 60:.2f} min" for row in nodes.itertuples()}
    nx.draw_networkx_labels(graph, label_positions, labels, font_size=6, verticalalignment="top", ax=ax)

    legend_handles = [Line2D([], [], marker=marker, linestyle="", color="grey", markeredgecolor="black", label=label)
                      for label, marker in marker_by_ce.items()]
    ax.legend(handles=legend_handles, title="Collision energy", loc="upper center", bbox_to_anchor=(0.5, 0),
              ncol=len(legend_handles), frameon=False)
    fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap="viridis_r"), ax=ax, label="log2(Spectrum Intensity)")

    ax.set_title(f"Molecular network | modified cosine ≥ {MIN_SCORE}, ≥ {MIN_MATCHED_PEAKS} matched peaks",
                 fontweight="bold")
    ax.axis("off")
    fig.savefig(pdf_path, bbox_inches="tight")
    plt.close(fig)


def main(arg_dic, mgf_name="MS2_consensus_spectra.mgf", output_prefix="molecular_network"):
    out_dir = arg_dic["paths"]["out"]
    consensus_mgf = os.path.join(out_dir, mgf_name)

    processor = make_filtering_processor()
    spectra_collection, filtered_collection = import_spectra(consensus_mgf, processor)
    print(f"{len(filtered_collection)}/{len(spectra_collection)} spectra passed the filters")

    score, matches = score_all_vs_all(filtered_collection,arg_dic)
    nodes = build_node_table(spectra_collection, filtered_collection)
    edges = build_edge_table(nodes, score, matches)
    graph = build_graph(nodes, edges)
    nodes = add_component_ids(nodes, graph)

    nodes.to_csv(os.path.join(out_dir, f"{output_prefix}_nodes.csv"), index=False)
    edges.to_csv(os.path.join(out_dir, f"{output_prefix}_edges.csv"), index=False)
    plot_network(graph, nodes, os.path.join(out_dir, f"{output_prefix}.pdf"))

    print(f"Molecular network: {graph.number_of_nodes()} nodes, {graph.number_of_edges()} edges -> {out_dir}")


if __name__ == "__main__":
    main(arg_dic)