# RugnuxTriageItem

A line of the pathology checklist of `_report.txt` (its SUMMARY), in the report's words. `ok`: looked for and not found; `attention`: its warning fired (its codes are in the report's PATHOLOGY_FLAGS); `serious`: a pathology that leaves no result to use - no lattice, or a merge without signal (the report's verdict FAILED or UNUSABLE); `not_measured`: it could not be looked for on this run. 

## Properties

Name | Type | Description | Notes
------------ | ------------- | ------------- | -------------
**label** | **str** | Name of the condition, e.g. \&quot;Twinning\&quot; - the summary row&#39;s label | 
**codes** | **List[str]** | The PATHOLOGY_FLAGS codes the line stands for, e.g. TWINNING | 
**severity** | **str** |  | 
**text** | **str** | The summary row&#39;s own words; empty where it has none | 
**detail** | **str** | The report&#39;s warnings that fired for it, one per line; absent where none fired | [optional] 

## Example

```python
from jfjoch_client.models.rugnux_triage_item import RugnuxTriageItem

# TODO update the JSON string below
json = "{}"
# create an instance of RugnuxTriageItem from a JSON string
rugnux_triage_item_instance = RugnuxTriageItem.from_json(json)
# print the JSON string representation of the object
print(RugnuxTriageItem.to_json())

# convert the object into a dict
rugnux_triage_item_dict = rugnux_triage_item_instance.to_dict()
# create an instance of RugnuxTriageItem from a dict
rugnux_triage_item_from_dict = RugnuxTriageItem.from_dict(rugnux_triage_item_dict)
```
[[Back to Model list]](../README.md#documentation-for-models) [[Back to API list]](../README.md#documentation-for-api-endpoints) [[Back to README]](../README.md)


