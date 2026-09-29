from pyinaturalist import get_observations, get_taxa
import pandas as pd
import time

# Step 1: Find the taxon ID for Acherontia atropos
taxon_search = get_taxa(q='Acherontia atropos')
taxon_id = taxon_search['results'][0]['id']
print(f"Taxon ID for Acherontia atropos: {taxon_id}")

# Step 2: Set parameters for the observation query
params = {
    'taxon_id': taxon_id,
    'verifiable': True,
    'per_page': 200,
    'page': 1,
    'locale': 'en',
    'preferred_place_id': 1  # Optional: set to global
}

# Step 3: Loop through all pages and collect observations
all_obs = []
while True:
    response = get_observations(**params)
    results = response['results']
    if not results:
        break
    all_obs.extend(results)
    print(f"Fetched page {params['page']}, total obs so far: {len(all_obs)}")
    params['page'] += 1
    time.sleep(1)  # Respect rate limits

# Step 4: Extract key fields and annotations
records = []
for obs in all_obs:
    annotations = {}
    for a in obs.get('annotations', []):
        attr = a.get('controlled_attribute')
        val = a.get('controlled_value')
        if attr and val:
            annotations[attr.get('label')] = val.get('label')
    
    record = {
        'id': obs['id'],
        'observed_on': obs.get('observed_on'),
        'place_guess': obs.get('place_guess'),
        'latitude': obs.get('geojson', {}).get('coordinates', [None, None])[1],
        'longitude': obs.get('geojson', {}).get('coordinates', [None, None])[0],
        'user': obs['user']['login'],
        'quality_grade': obs['quality_grade'],
        'life_stage': annotations.get('Life Stage', None),
        'sex': annotations.get('Sex', None),
        'photos': [photo['url'] for photo in obs.get('photos', [])],
        'uri': obs['uri'],
    }
    records.append(record)

# Step 5: Convert to DataFrame and save
df = pd.DataFrame(records)
df.to_csv('acherontia_atropos_observations.csv', index=False)
print(f"Saved {len(df)} observations to CSV.")
