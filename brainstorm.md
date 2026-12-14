1) Initialize object's data from a CSV file loading R rows of 300 letters into a data structure (ex. dataframe)
2) Create an R x R matrix with the computed hamming distance of every combination of two distinct rows, where R1 < R2 (to populate only the lower triangular half of the matrix). Initialize the rest of the matrix with null
3) Create a dictionary of species ids as keys and a list of R indices as values. Populate the dictionary with rows where the distance is <=1, meaning that two rows differ in at most one position and are therefore categorized into the same species.
4) Evaluation:

4.1) First pass: Only look at elements of the matrix that have a hamming distance of <=2

- TWO CASES:
1) Neither the row_id nor column_id is categorized into species yet --> Create new species with row_id, column_id
2) If row_id is already categorized and column_id isn't --> Add column_id to the species of row_id. If column_id is already categorized and row_id isn't --> Add row_id to the species of column_id.
3) Calculate the variance or WCSS of distances within a species.

4.2) Second pass: Grouping species where a read categorized in one species is close (meaning a Hamming distance of <=2) to a read categorized in another species.

1) Create a matrix with the reads from species A as rows and reads from species B as columns. Fill in the matrix with the Hamming distance between each read.
2) Calculate the distance between two species as the average of the matrix.
3) Show 10 highest and 10 lowest groups of species.

4.3) Merging species
1) If two reads belonging to different species have a Hamming distance of <=2, consider merging the species into one according to the following criteria:
- The number of reads in one species with a Hamming distance of <=2 from a read in the other species is greater than X% of all combinations of reads across both species. Evaluate different values of X% to determine the most accurate threshold. Create a visualization that demonstrates the best X.

4.4) Handling reads that do not belong to any species
1) Merge any ungrouped reads with the first species where the Hamming distance is 3 to the closest read of that species.
2) Repeat step 1 increasing Hamming distance by 1 until there are no ungrouped reads.
3) Report Hamming distances above 2 with a count of reads included.

4.5) Repeat 4.3 with a Hamming distance of 3 and X=0.

4.5) Repeat 4.3 with a Hamming distance of 4 and X=0.