from GEnie_framework.workflows import GEAWorkflow

if __name__ == "__main__":
    full_gea_pipeline = GEAWorkflow()
    dataset_files = {'SNP':('Cameroon Gambiae SNP','local_geno.zarr'),
                     'Env':('Cameroon Gambiae Env','wild_gambiae_samples_w_temp.csv'),}
    pop_params = {'color': 'admin1_name', 'pca_region': None}
    lfmm_params ={'k': None, 'snp_test_filename': 'test_full_workflow.geno',
                       'env_filename': 'sample_x_high_temp.env',
                       'selected_env_vars': ['Mean Daily Max Temp in Warmest Month'],
                       'lfmm_region_option': {'2L': [(20_000_000, 41_000_000)]}, 'impute_method': '0'}
    params = {'Pop':pop_params,'LFMM':lfmm_params}
    full_gea_pipeline.compleWorkflow(dataset_files,params)


