import os
from matchms import SpectraProcessor
from matchms.importing import load_ms2_dataset
from matchms.filtering import (
    harmonize_missing_entries,
    select_by_relative_intensity,
    require_minimum_number_of_peaks,
)
from matchms.similarity import ModifiedCosineHungarian

def make_filtering_processor():
    processor = SpectraProcessor(
    filters=[
        "harmonize_missing_entries",
        ("select_by_relative_intensity", {"intensity_from": 0.05}),
        ("require_minimum_number_of_peaks", {"n_required": 5}),
    ]
)
    return processor


def import_spectra(consensus_mgf,processor):
    spectra_collection = load_ms2_dataset(consensus_mgf)


    report = processor.create_processing_report()


    filtered_collection = processor.process_collection(spectra_collection,processing_report=report)


    #print(report.to_dataframe())

    return filtered_collection

def molecular_networking(filtered_collection):
    similarity = ModifiedCosineHungarian(
    tolerance=0.05,
    remove_precursor=True,
    noise_cutoff=None,
)

    scoring = similarity.matrix(filtered_collection)
    score_matrix = scoring["score"].to_array()
    matches_matrix = scoring["matches"].to_array()

    meta = filtered_collection.metadata.reset_index(drop=True)
    print(meta.columns.tolist()) 

    peaks = scoring["matches"] > 6
    high_similarity = scoring["score"] > 0.7

    #print(matches_matrix,high_similarity)


def main(arg_dic):
    consensus_mgf = os.path.join(arg_dic["paths"]["out"], "MS2_consensus_spectra.mgf")

    processor = make_filtering_processor()

    filtered_collection = import_spectra(consensus_mgf,processor)

    molecular_networking(filtered_collection)



if __name__ == "__main__":
    main(arg_dic)