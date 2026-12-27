# DarkMaskSettings

Settings for collection of dark images to be used for mask calculation

## Properties

Name | Type | Description | Notes
------------ | ------------- | ------------- | -------------
**detector_threshold_ke_v** | **float** | Energy threshold for dark image collection | [default to 3.5]
**frame_time_us** | **int** | Time between frames for dark image collection | [default to 10000]
**number_of_frames** | **int** | Number of frames for dark image collection; zero means no dark collection | [default to 1000]
**max_allowed_pixel_count** | **int** | Maximum count in a pixel considered normal (not-masked) | [default to 1]
**max_frames_with_signal** | **int** | Maximum number of frames with signal in a pixel considered normal (not-masked) | [default to 10]

## Example

```python
from jfjoch_client.models.dark_mask_settings import DarkMaskSettings

# TODO update the JSON string below
json = "{}"
# create an instance of DarkMaskSettings from a JSON string
dark_mask_settings_instance = DarkMaskSettings.from_json(json)
# print the JSON string representation of the object
print(DarkMaskSettings.to_json())

# convert the object into a dict
dark_mask_settings_dict = dark_mask_settings_instance.to_dict()
# create an instance of DarkMaskSettings from a dict
dark_mask_settings_from_dict = DarkMaskSettings.from_dict(dark_mask_settings_dict)
```
[[Back to Model list]](../README.md#documentation-for-models) [[Back to API list]](../README.md#documentation-for-api-endpoints) [[Back to README]](../README.md)


