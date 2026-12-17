from GEnie_framework.workflows import GEAWorkflow

if __name__ == "__main__":
    full_gea_pipeline = GEAWorkflow()
    dataset_files = {'SNP': ('Cameroon Gambiae SNP', 'local_geno.zarr'),
                     'Env': ('Cameroon Gambiae Env', 'wild_gambiae_samples_w_temp.csv'), }
    full_gea_pipeline.loadData(dataset_files=dataset_files)
    raw_3l = full_gea_pipeline.snp_ds.getSNPsInRegion({'3L': [(15_000_000, 41_000_000)]})
    pruned_3l = full_gea_pipeline.snp_ds.pruneSNPs({'3L': [(15_000_000, 41_000_000)]})
    print(raw_3l)
    print(pruned_3l)
    print("Before LD prune:", raw_3l.sizes["variants"])
    print("After LD prune: ", pruned_3l.sizes["variants"])

    """
        full_gea_pipeline = GEAWorkflow()
    dataset_files = {'SNP':('Cameroon Gambiae SNP','local_geno.zarr'),
                     'Env':('Cameroon Gambiae Env','wild_gambiae_samples_w_temp.csv'),}
    pop_params = {'Pop': {'color': 'admin1_name', 'pca_region': None}}
    lfmm_params = { 'LFMM': {'k': None, 'snp_test_filename': 'test_full_workflow.geno',
                       'env_filename': 'sample_x_high_temp.env',
                       'selected_env_vars': ['Mean Daily Max Temp in Warmest Month'],
                       'lfmm_region_option': {'2L': [(20_000_000, 41_000_000)]}, 'impute_method': '0'}}
    params = {'Pop': {'color': 'admin1_name', 'pca_region': None},
              'LFMM': {'k': '1', 'snp_test_filename': 'test_full_workflow.geno',
                       'env_filename': 'sample_x_high_temp.env',
                       'selected_env_vars': ['Mean Daily Max Temp in Warmest Month'],
                       'lfmm_region_option': {'2L': [(20_000_000, 41_000_000)]}, 'impute_method': '0', }}
    full_gea_pipeline.compleWorkflow(dataset_files,params)
    """

