import malariagen_data
import os
import rasterio
import xarray as xr

bioclim_vars = {'bio01': 'Mean Annual Temp', 'bio02': 'Mean Diurnal Temperature Range', 'bio03': 'Isothermality',
                    'bio04': 'Temperature Seasonality', 'bio05': 'Mean Daily Max Temp in Warmest Month',
                    'bio10': 'Mean Daily Max Temp in Warmest Quarter', 'bio12': 'Annual Precipitation',
                    'bio15': 'Precipitation Seasonality'}
folder = 'Data/Chelsa BioClim 1981-2010/'
ag3 = malariagen_data.Ag3()

def getDataFromMalariaGen():
    ag3_samples = ag3.sample_metadata()
    wild_samples = ag3_samples[(ag3_samples['is_surveillance'] == True) & (ag3_samples['unrestricted_use'] == True)]
    return wild_samples

def getClimateData(samples,selected_vars='all'):
    bioclim_files = os.listdir(folder)

    climate_df = samples.set_index('sample_id')[['latitude', 'longitude']]

    if selected_vars == 'all':
        climate_vars = bioclim_vars
    else:
        climate_vars = {key: value for key, value in bioclim_vars.items() if key in selected_vars}

    for file in bioclim_files:
        var = file.split('_')[1]
        if var in climate_vars.keys():
            with rasterio.open(folder + file) as src:

                if var in ['bio01', 'bio05', 'bio10']:
                    offset = -273.15
                else:
                    offset = 0

                temp_points = [val for val in rasterio.sample.sample_gen(src,
                                                                         xy=list(climate_df[['longitude',
                                                                                             'latitude']].itertuples(
                                                                             index=False, name=None)),
                                                                         )]

                climate_df.loc[:, climate_vars[var]] = [val[0] * .1 + offset for val in temp_points]
    return climate_df

def getGenomeWideSNPs(sample_sets,site_mask,min_minor_ac):
    genome_wide_snp = ag3.biallelic_snp_calls(region=ag3.contigs, sample_sets=sample_sets, site_mask=site_mask,
                                              min_minor_ac=min_minor_ac)
    return genome_wide_snp

def mergeSNPandEnvData(samples,snp):
    meta_cols = ['taxon', 'year', 'location', 'latitude', 'longitude', 'admin2_name', 'admin1_name', 'country',
                 'sex_call']
    meta_xr = xr.Dataset.from_dataframe(samples)
    sample_data_x_snp = xr.merge([snp.swap_dims({'samples': "sample_id"}), meta_xr], join="left")
    return sample_data_x_snp


if __name__ == '__main__':
    sample_sets = ['AG1000G-CM-B']
    selected_vars = ['bio05', 'bio12']

    print('Getting Mosquito Samples')
    surv_samples = getDataFromMalariaGen()
    print('Getting Climate Data')
    climate_df = getClimateData(surv_samples,selected_vars)

    print('Merging Samples with Climate Data')
    wild_samples_w_env = surv_samples.set_index('sample_id').join(climate_df.drop(['latitude', 'longitude'], axis=1))
    wild_samples_w_env = wild_samples_w_env[(wild_samples_w_env['taxon'] == 'gambiae')]

    print('Getting Genome Wide SNPs')
    site_mask = "gamb_colu"
    min_minor_ac = 0.05
    genome_wide_snp = getGenomeWideSNPs(sample_sets, site_mask, min_minor_ac)

    print('Saving to file...')
    genome_wide_snp.to_netcdf('genome_wide_snp_only.nc')



    print('Filtering for Gambiae Only')
    gambiae_samples = wild_samples_w_env['sample_id'].values.astype('str')
    genome_wide_snp = genome_wide_snp.sel(samples=genome_wide_snp["sample_id"].isin(gambiae_samples).values)

    print('Merging SNPs with Metadata')
    sample_data_x_snp = mergeSNPandEnvData(wild_samples_w_env,genome_wide_snp)


    sample_data_x_snp.to_netcdf('genome_wide_snp_w_vars.nc')