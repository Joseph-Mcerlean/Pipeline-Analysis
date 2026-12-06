\#!/bin/bash





\# Extract the contents of the file

unzip sequences\_by\_outlet.zip



\# Remove the original zip file

rm sequences\_by\_outlet.zip



\# Move into the directory and append the name of the outlet to every file

cd sequences\_by\_outlet

for p in \*/\*; do \[ -f "$p" ] \&\& mv -i "$p" "${p%/\*}/${p/\\//.}"; done



\# Move the files from each outlet subdirectory into a single working directory, entitled "combined\_sequences")



mkdir combined\_outlets.dir

cd ..

find sequences\_by\_outlet -type f -exec mv -nv -t 'sequences\_by\_outlet/combined\_outlets.dir' -- {} +



\# Move into the new sub-directory and add the name of the outlet to the fasta header of each file

cd sequences\_by\_outlet



cd combined\_outlets.dir



for file in ./\*.fasta;

do

&#x20;   name="${file##\*/}"

&#x20;   name="${name%.fasta}"

&#x20;   sed -i "s/^>.\*/\&\_${name}/" "$file"

done



\# create a multi-fasta file for downstream sequence alignment in R

cat \*.fasta > complete\_fasta.1



\#remove the original outlet sub-directories

cd ..

rm -r outlet\_01 outlet\_02 outlet\_03 outlet\_04 outlet\_05 outlet\_06 outlet\_07 outlet\_08

