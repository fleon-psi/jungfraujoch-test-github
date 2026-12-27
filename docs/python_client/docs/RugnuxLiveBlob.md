# RugnuxLiveBlob

A blob of positive mFo-DFc density the refined model leaves unexplained, with its likely reading: a rule on what is measured, to point a person at the density - not an identification. 

## Properties

Name | Type | Description | Notes
------------ | ------------- | ------------- | -------------
**kind** | **str** |  | 
**x** | **float** | Centroid, Cartesian Angstrom, in the frame of the refined model (&#x60;/rugnux/model.cif&#x60;) | 
**y** | **float** |  | 
**z** | **float** |  | 
**peak_sigma** | **float** | The highest point, in map sigma | 
**volume_a3** | **float** | Volume above 3 sigma, in cubic Angstrom | 
**nearest_atom** | **str** | e.g. \&quot;OG1 THR A42\&quot; | 
**nearest_atom_distance_a** | **float** | Absent where no atom is within 12 Angstrom | [optional] 
**anomalous_sigma** | **float** | The anomalous difference map&#39;s peak height within 1 Angstrom of the blob&#39;s peak, in the map&#39;s sigma. Absent where there is no anomalous map (&#x60;anomalous_map&#x60;); a measure of the blob only where the data carry anomalous signal (&#x60;anomalous_signal&#x60;), noise otherwise.  | [optional] 

## Example

```python
from jfjoch_client.models.rugnux_live_blob import RugnuxLiveBlob

# TODO update the JSON string below
json = "{}"
# create an instance of RugnuxLiveBlob from a JSON string
rugnux_live_blob_instance = RugnuxLiveBlob.from_json(json)
# print the JSON string representation of the object
print(RugnuxLiveBlob.to_json())

# convert the object into a dict
rugnux_live_blob_dict = rugnux_live_blob_instance.to_dict()
# create an instance of RugnuxLiveBlob from a dict
rugnux_live_blob_from_dict = RugnuxLiveBlob.from_dict(rugnux_live_blob_dict)
```
[[Back to Model list]](../README.md#documentation-for-models) [[Back to API list]](../README.md#documentation-for-api-endpoints) [[Back to README]](../README.md)


