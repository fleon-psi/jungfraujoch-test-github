# RugnuxLiveFrameRange

A stretch of a rotation sweep the merge did not take at face value: downgraded (merged at the reduced weight its own scale and sigmas give it) or rejected (nothing of it reached the merge), with the reason the sweep-quality diagnostic saw - the lines of the report's SWEEP section. 

## Properties

Name | Type | Description | Notes
------------ | ------------- | ------------- | -------------
**first_image** | **int** | First image of the stretch, inclusive, numbered as the collection&#39;s images | 
**last_image** | **int** | Last image of the stretch, inclusive | 
**disposition** | **str** |  | 
**reason** | **str** | What was seen over the stretch, e.g. \&quot;out of beam\&quot;, \&quot;no diffraction\&quot;, \&quot;radiation damage\&quot; | 

## Example

```python
from jfjoch_client.models.rugnux_live_frame_range import RugnuxLiveFrameRange

# TODO update the JSON string below
json = "{}"
# create an instance of RugnuxLiveFrameRange from a JSON string
rugnux_live_frame_range_instance = RugnuxLiveFrameRange.from_json(json)
# print the JSON string representation of the object
print(RugnuxLiveFrameRange.to_json())

# convert the object into a dict
rugnux_live_frame_range_dict = rugnux_live_frame_range_instance.to_dict()
# create an instance of RugnuxLiveFrameRange from a dict
rugnux_live_frame_range_from_dict = RugnuxLiveFrameRange.from_dict(rugnux_live_frame_range_dict)
```
[[Back to Model list]](../README.md#documentation-for-models) [[Back to API list]](../README.md#documentation-for-api-endpoints) [[Back to README]](../README.md)


