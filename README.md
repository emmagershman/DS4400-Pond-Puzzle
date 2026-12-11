# Puzzle: What Lives in the Pond?
Ecologists can take a census of a pond without catching a single fish. Pond water is full of DNA that everything living there sheds (skin, scales, waste, eggs), all mixed together in one jar.

DNA is a long string of four letters: A, C, G and T. Every animal in the pond carries the same gene, and each species has its own version of it: mostly the same letters, with some positions changed. The lab copies one 300-letter stretch of this gene out of every scrap of DNA in the jar. Each copy, a read, is a string of exactly 300 letters, lined up so that position 17 of one read is the same spot in the gene as position 17 of any other. Every read comes from one organism, but nothing says which.

The first 48 letters of the first four reads in the jar:

- read 1:  CACTAAGTAGAGACTACAGTACCGGATCACCACTACATGTCACCCGAT ...
- read 2:  AACTAAGTAAAGACTACAGAACTGGATCGCCACTAGATGTCACGTGAT ...
- read 3:  CACTGAGTAGGGACTGCAAGACCGGATCGCCACTAGGCGTCACGCGAT ...
- read 4:  CACTGAGTAGGGACTGCAAGACCGGATCGCCACTAGGCGTCACGCGAT ...
Over all 300 positions, reads 3 and 4 differ at 4 letters, and reads 1 and 3 at 43.

The species in a pond evolved from common ancestors, so species that split apart long ago differ at many positions, and close relatives at only a few. Two individuals of one species differ at a position or two, and the machine misreads about 1 letter in 200 (about 1.5 misread letters per read). Nobody has catalogued these species' genes, so there is nothing to look a read up in.

## Your goal: how many species live in the pond, and how much of the DNA comes from each?

pond_reads.csv holds 2000 reads from one jar: one row per read, column pos1 its first letter, pos2 its second, and so on.

Pond (in pond.py) made that file with its default settings and a secret seed. Each Pond(seed=...) is a fresh jar of the same kind (its own number of species, some common, some rare), with the truth attached, so you can try your method on as many ponds as you like and see how well it works. pond.reads holds a pond's reads. pond.evaluate(label) takes your guess of which reads come from the same species (one label per read; reads with the same label are one species) and reports how many species there really are, how many of them you found and how many of your groups aren't a real species. Anything on a pond whose name starts with an underscore (e.g. pond._species) is the hidden truth: peeking at it is cheating.

- How many species live in the pond of pond_reads.csv, and what fraction of its reads comes from each?
- How well does your method work on fresh ponds: how often is your count right, and which species do you miss?
- How rare can a species be (how few of the 2000 reads) and still be found reliably?
