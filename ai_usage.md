Primary Uses of AI:
- Short Code Excerpts
- Code Troubleshooting
- Improving Performance


Model: Gemini
Issue: LEA was very slow at loading files in R
Starting Prompt: fastest way to load R files into matrix
Response: Recommended using the data.table function
Action Took: Instead of reading file directly into the LFMM model, used data.table to quickly load as matrix and
used that as the arguement

Model: Gemini
Issue: Very slow performance, largely in the R script 
Starting Prompt: 
Response: 
Action Took: 

Model: Gemini
Issue: Troubleshooting alternative imputing function
Starting Prompt: got this error: IndexError: only integers, slices (`:`), ellipsis (`...`), numpy.newaxis (`None`) and 
integer or boolean arrays are valid indices. 
Here's the code: imputed_variants = xr.apply_ufunc(lambda x: stats.mode(x['call_genotype'],axis=-1,nan_policy="omit", keepdims=False),
 subset,dask="parallelized",output_dtypes=[int]) 
What does that error mean and how to fix
Response: Xr.apply_unfunc expects a xarray Dataset (can't use a string to index an xr array) and 
scipy.stats.mode returns a tuple-like ModeResult(mode, count)  so .mode is needed to get the int
Action Took: Replaced imputed_variants with the suggested line
imputed_variants = xr.apply_ufunc(
    lambda x: stats.mode(x, axis=-1, nan_policy="omit", keepdims=False).mode,
    subset['call_genotype'],
    input_core_dims=[['samples']],  # changed from Gemini's suggested 'ploidy' 
    dask="parallelized",
    output_dtypes=[int]
)