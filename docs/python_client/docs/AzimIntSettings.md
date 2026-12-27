# AzimIntSettings


## Properties

Name | Type | Description | Notes
------------ | ------------- | ------------- | -------------
**polarization_corr** | **bool** | Apply polarization correction for azimuthal integration (polarization factor must be configured in dataset settings) | [default to True]
**solid_angle_corr** | **bool** | Apply solid angle correction for azimuthal integration | [default to True]
**high_q_recip_a** | **float** | Upper q limit of the azimuthal integration [1/Angstrom]. Optional: if omitted, the integration (and the adaptive spot detection that shares these q bins) extends to the highest q the detector reaches.  | [optional] 
**low_q_recip_a** | **float** |  | 
**q_spacing** | **float** | Width of a Q bin [1/Angstrom], for linear binning only. Linear binning takes either this or &#x60;q_bins&#x60;, not both; with neither, the spacing is 0.01 1/Angstrom.  | [optional] 
**q_bins** | **int** | Number of Q bins between low and high Q. Required for &#x60;log10&#x60; binning; for &#x60;linear&#x60; binning an alternative to &#x60;q_spacing&#x60;.  | [optional] 
**q_binning** | [**QBinning**](QBinning.md) |  | [optional] [default to QBinning.LINEAR]
**azimuthal_bins** | **int** | Numer of azimuthal (phi) bins; 1 &#x3D; standard 1D azimuthal integration | [optional] [default to 1]
**force_cpu** | **bool** | Force CPU processing of azimuthal integration in the FPGA data acquisition workflow. This allows to extend number of azimuthal integration bins, as well as to calculate standard deviation of the azimuthal integration results.  | [optional] [default to False]

## Example

```python
from jfjoch_client.models.azim_int_settings import AzimIntSettings

# TODO update the JSON string below
json = "{}"
# create an instance of AzimIntSettings from a JSON string
azim_int_settings_instance = AzimIntSettings.from_json(json)
# print the JSON string representation of the object
print(AzimIntSettings.to_json())

# convert the object into a dict
azim_int_settings_dict = azim_int_settings_instance.to_dict()
# create an instance of AzimIntSettings from a dict
azim_int_settings_from_dict = AzimIntSettings.from_dict(azim_int_settings_dict)
```
[[Back to Model list]](../README.md#documentation-for-models) [[Back to API list]](../README.md#documentation-for-api-endpoints) [[Back to README]](../README.md)


