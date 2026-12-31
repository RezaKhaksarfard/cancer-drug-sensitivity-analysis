
from cancer_drug_sensitivity_analysis.data_processing.process_somatic_mutation import process_mutation_data
from cancer_drug_sensitivity_analysis.data_processing.process_expression import process_expression_data
from cancer_drug_sensitivity_analysis.data_processing.integrate_data import process_integrated_features


if __name__ == "__main__":

    mutation_data = process_mutation_data()
    expression_data = process_expression_data()
    integrated_data = process_integrated_features()
