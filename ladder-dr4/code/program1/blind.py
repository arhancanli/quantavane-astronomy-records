import os,json,struct
f=(__import__('os').path.abspath(__import__('os').environ.get('WORK','work'))+'/program1/.blind.json')
if os.path.exists(f): print('exists')
else:
    u=lambda:struct.unpack('Q',os.urandom(8))[0]/2**64*2-1
    json.dump(dict(delta_uas=30*u(),M=0.15*u()),open(f,'w'));print('written, not shown')
