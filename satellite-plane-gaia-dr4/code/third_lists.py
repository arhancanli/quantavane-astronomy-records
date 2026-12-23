import json,os
B=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); B4=['Carina II','Carina III','Horologium I','Hydrus I']; S6=B4+['Phoenix II','Reticulum II']
r=json.load(open(B+'/data/orbit_data.json')); own={k:round(sum(x[-1] for x in v)/len(v),3) for k,v in r.items()}
V={'Canes Venatici I':.325,'Canes Venatici II':.325,'Carina II':.97,'Carina III':.99,'Crater II':.125,'DELVE 2':.93,'Grus II':.275,'Horologium I':.93,'Hydra II':.275,'Hydrus I':.955,'Phoenix II':.95,'Reticulum II':.8,'Tucana II':.29,'Tucana IV':.24}
json.dump(dict(lists={'Battaglia 2022 likely + possible + captured (8)':S6+['Tucana IV','Grus II'],'Vasiliev 2024 present members (7 with DR4)':S6+['DELVE 2'],'Vasiliev 2024 present + past P>0.2 (13)':S6+['DELVE 2','Canes Venatici I','Canes Venatici II','Grus II','Hydra II','Tucana II','Tucana IV'],'own orbits, bound more than half of 3 Gyr, P>0.5':[k for k,p in own.items() if p>.5]},prob=own,prob_vas=V),open(B+'/data/lists_extra.json','w'),indent=0)
print({k:p for k,p in own.items() if p>.01})
