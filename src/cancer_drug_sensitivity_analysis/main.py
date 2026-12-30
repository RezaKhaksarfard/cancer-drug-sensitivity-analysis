
from cancer_drug_sensitivity_analysis.data_processing.process_somatic_mutation import process_mutation_data
from cancer_drug_sensitivity_analysis.data_processing.process_expression import process_expression_data


if __name__ == "__main__":

    mutation_data = process_mutation_data()
    expression_data = process_expression_data()
