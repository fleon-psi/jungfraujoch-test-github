# RugnuxLiveStep


## Properties

Name | Type | Description | Notes
------------ | ------------- | ------------- | -------------
**title** | **str** |  | 
**started_s** | **float** | Start of the step, since the first image (negative if before it) | 
**duration_s** | **float** | Set once the next step starts or the run ends | [optional] 
**notes** | **List[str]** | What the step found (e.g. lattice, space group) | 

## Example

```python
from jfjoch_client.models.rugnux_live_step import RugnuxLiveStep

# TODO update the JSON string below
json = "{}"
# create an instance of RugnuxLiveStep from a JSON string
rugnux_live_step_instance = RugnuxLiveStep.from_json(json)
# print the JSON string representation of the object
print(RugnuxLiveStep.to_json())

# convert the object into a dict
rugnux_live_step_dict = rugnux_live_step_instance.to_dict()
# create an instance of RugnuxLiveStep from a dict
rugnux_live_step_from_dict = RugnuxLiveStep.from_dict(rugnux_live_step_dict)
```
[[Back to Model list]](../README.md#documentation-for-models) [[Back to API list]](../README.md#documentation-for-api-endpoints) [[Back to README]](../README.md)


