# RugnuxStatus


## Properties

Name | Type | Description | Notes
------------ | ------------- | ------------- | -------------
**enable** | **bool** | Rugnux live mode is enabled | 
**reserved_cpus** | **int** | CPU threads left to the receiver and the image pusher while rugnux runs | 
**deadline_s** | **float** | Seconds after the last image at which the analysis is cut; 0 means no cutoff | [optional] 
**refine_solvent** | **bool** | The refinement of a placed model also builds the solvent | 
**force_still** | **bool** | DECTRIS rotation collections are processed as stills | 
**stills_downsample** | **int** | Serial collections, 1 of every this many images analysed on average | [optional] 
**stills_prepass_images** | **int** | Serial collections, the first images the pre-pass looks at | [optional] 
**model_loaded** | **bool** | A model was uploaded with &#x60;PUT /config/rugnux/model&#x60; | 
**model_size_bytes** | **int** | Size of the uploaded model file | [optional] 

## Example

```python
from jfjoch_client.models.rugnux_status import RugnuxStatus

# TODO update the JSON string below
json = "{}"
# create an instance of RugnuxStatus from a JSON string
rugnux_status_instance = RugnuxStatus.from_json(json)
# print the JSON string representation of the object
print(RugnuxStatus.to_json())

# convert the object into a dict
rugnux_status_dict = rugnux_status_instance.to_dict()
# create an instance of RugnuxStatus from a dict
rugnux_status_from_dict = RugnuxStatus.from_dict(rugnux_status_dict)
```
[[Back to Model list]](../README.md#documentation-for-models) [[Back to API list]](../README.md#documentation-for-api-endpoints) [[Back to README]](../README.md)


