import os, sys
# usage: 31_bundle.py <attach_dir> <out.txt> <file1> <file2> ...  (concatenate minor tables, ### headers; removes originals)
d,out,names=sys.argv[1],sys.argv[2],sys.argv[3:]
have=[n for n in names if os.path.exists(os.path.join(d,n))]
with open(os.path.join(d,out),"w") as fo:
    fo.write("Minor tables of this entry, concatenated to stay under the 100-file limit. Each table follows a line '### <original file name>'.\n")
    for n in have:
        fo.write("\n### %s\n"%n); s=open(os.path.join(d,n)).read(); fo.write(s if s.endswith("\n") else s+"\n")
for n in have: os.remove(os.path.join(d,n))
print(out,len(have),"tables",os.path.getsize(os.path.join(d,out))//1024,"KB")
