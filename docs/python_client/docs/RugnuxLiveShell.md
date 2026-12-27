# RugnuxLiveShell

A resolution shell of the merge: a row of the shell table of `_report.txt`, with R_split from its serial statistics and R-free from its MODEL VALIDATION, on the same shells. Fractions, not percent. A quantity not measured for this shell or this run is absent. 

## Properties

Name | Type | Description | Notes
------------ | ------------- | ------------- | -------------
**d_min** | **float** | High-resolution limit of the shell, in Angstrom (the row label of the report&#39;s table) | 
**d_max** | **float** | Low-resolution limit of the shell, in Angstrom | 
**n_obs** | **int** | Observations merged | 
**n_unique** | **int** | Unique reflections | 
**completeness** | **float** |  | [optional] 
**multiplicity** | **float** |  | [optional] 
**i_over_sigma** | **float** | Mean I/sigma(I) of the merged reflections | [optional] 
**r_meas** | **float** | Rotation only, as in the report | [optional] 
**cc_half** | **float** | CC1/2 of the shell table | [optional] 
**cc_ref** | **float** | CC against the reference data, where reference data were given | [optional] 
**r_split** | **float** | Serial data only, with every frame whole in one half-set | [optional] 
**r_free** | **float** | R-free of the placed model (as given, not refined) over the shell&#39;s free reflections. In &#x60;overall&#x60;, the R-free of the model the run ended with: the refined model&#39;s (&#x60;model.refinement.r_free&#x60;) where rugnux refined it, else the placed model&#39;s (&#x60;model.r_free&#x60;).  | [optional] 

## Example

```python
from jfjoch_client.models.rugnux_live_shell import RugnuxLiveShell

# TODO update the JSON string below
json = "{}"
# create an instance of RugnuxLiveShell from a JSON string
rugnux_live_shell_instance = RugnuxLiveShell.from_json(json)
# print the JSON string representation of the object
print(RugnuxLiveShell.to_json())

# convert the object into a dict
rugnux_live_shell_dict = rugnux_live_shell_instance.to_dict()
# create an instance of RugnuxLiveShell from a dict
rugnux_live_shell_from_dict = RugnuxLiveShell.from_dict(rugnux_live_shell_dict)
```
[[Back to Model list]](../README.md#documentation-for-models) [[Back to API list]](../README.md#documentation-for-api-endpoints) [[Back to README]](../README.md)


