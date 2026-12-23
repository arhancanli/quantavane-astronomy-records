import sys,time; sys.path.insert(0,'.'); from wd2_schema import run; import csv
run('cols_near',"select column_name,unit,description from tap_schema.columns where table_name='gaiadr4.nearest_stars_dynamics'"); print([r['column_name'] for r in csv.DictReader(open('data/cols_near.csv'))])
print(run('near','select * from gaiadr4.nearest_stars_dynamics where source_id in (470826482637310848,3320184202856435840,2552928187080872832,5717278911884258176)')[:200]); print('RESULT q6')
