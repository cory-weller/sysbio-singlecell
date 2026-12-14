# Pre-run:

#TODO: turn this into pure python within body of code outside of the rules.

```R
module load R/4.3
Rscript src/get-overlapping-libraries.R DATA/syn51753257/AMP-AD_DiverseCohorts_assay_multiome_metadata.csv DATA/overlapping-library-pairs.txt
```



```R


library(data.table)
library(foreach)

# Q: Does any pair of libraries ever have more than one sample in common?
# Stated differently, can a pair of libraries uniquely be assigned to a donor?
file_list <- list.files('DATA/FREEMUXLET/FINGERPRINTS/', full.names=T)

dat <- foreach(file=file_list, .combine='rbind') %do% {
    fread(file)
}

# Duplicate table with inverse matches
dat2 <- copy(dat)
setcolorder(dat2, c('RIGHT_GROUP_VALUE','LEFT_GROUP_VALUE','LOD_SCORE'))
setnames(dat2, c('LEFT_GROUP_VALUE','RIGHT_GROUP_VALUE','LOD_SCORE'))
dat <- rbindlist(list(dat, dat2))
setnames(dat, 'LEFT_GROUP_VALUE', 'LIBSUBSET1')
setnames(dat, 'RIGHT_GROUP_VALUE', 'LIBSUBSET2')
dat[, subset_pair := paste(sort(c(LIBSUBSET1,LIBSUBSET2)), collapse='_'), by=.I]


dat[, 'LIB1' := tstrsplit(LIBSUBSET1, split='\\.')[1]]
dat[, 'LIB2' := tstrsplit(LIBSUBSET2, split='\\.')[1]]
dat <- dat[!is.na(LOD_SCORE)][LIB1 != LIB2]

# dat[, pool_pair := paste0(LIB1, '_', LIB2)]

# 253 in 3 pools
# 181 in 2 pools
# (which makes 434 with > 1 sample)
# 19  in 1 pool
dat1 <- unique(copy(dat[LOD_SCORE > 100]))

# Assign reciprocal best match with CheckFingerprints LOD score > 100

lib1s <- copy(dat1[, .SD, .SDcols=c('LIBSUBSET1','LIBSUBSET2','LOD_SCORE')])
setnames(lib1s, c('SUBJECT','QUERY','LOD_SCORE'))
#lib1s <- lib1s[SUBJECT < QUERY]
lib1s <- lib1s[lib1s[, .I[which.max(LOD_SCORE)], by = SUBJECT]$V1]

lib2s <- copy(dat1[, .SD, .SDcols=c('LIBSUBSET1','LIBSUBSET2','LOD_SCORE')])
setnames(lib2s, c('SUBJECT','QUERY','LOD_SCORE'))
#lib2s <- lib2s[SUBJECT > QUERY]
lib2s <- lib2s[lib2s[, .I[which.max(LOD_SCORE)], by = SUBJECT]$V1]




recip_hits <- merge(lib1s, lib2s, by=c('QUERY','SUBJECT'), all=F)[SUBJECT < QUERY][LOD_SCORE.x == LOD_SCORE.y]
recip_hits[, 'LOD_SCORE.y' := NULL]
setnames(recip_hits, 'LOD_SCORE.x','LOD_SCORE')
setcolorder(recip_hits, c('SUBJECT','QUERY','LOD_SCORE'))

recip_hits[, subset_pair := paste(c(SUBJECT,QUERY), collapse='_'), by=.I]
recip_hits[, 'LIB1' := tstrsplit(SUBJECT, split='\\.')[1]]
recip_hits[, 'LIB2' := tstrsplit(QUERY, split='\\.')[1]]
recip_hits[, pool_pair := paste0(LIB1, '_', LIB2)]
recip_hits[pool_pair %in% doubles$pool_pair]

# 140 reciprocal best-hits with LOD score > 100 for donors that exist in exactly two pools (280 samples from 140 donors)
# 157 trios with 1st-best LOD > 100 and 2nd-best LOD > 50 (471 samples from 157 donors)
# of remaining 103 trios, NNN confident pairs of 2/3 (reciprocal best match)

trios[, poolpair1 := paste0(LIB1, '_', LIB2)]
trios[, poolpair2 := paste0(LIB2, '_', LIB3)]

recip_hits[! pool_pair %in% doubles$

# Build table of pair-donor combos
pools <- fread('DATA/syn51753257/AMP-AD_DiverseCohorts_assay_multiome_metadata.csv')
pools <- pools[, .SD, .SDcols=c('specimenID','libraryBatch')]
pools[, individualID := tstrsplit(specimenID, split='_')[1]]

onepool <- pools[individualID %in% pools[, .N, by=individualID][N==1]$individualID]
twopools <- pools[individualID %in% pools[, .N, by=individualID][N==2]$individualID]
threepools <- pools[individualID %in% pools[, .N, by=individualID][N==3]$individualID]

all_libs <- unique(pools$libraryBatch)

combos <- unique(CJ(L1=all_libs, L2=all_libs)[L1 != L2])[L1 < L2]

if(! file.exists('overlap_donor_combos.RDS')) {
    o <- foreach(i=1:nrow(combos), .combine='rbind') %do% {
        lib_1 <- combos[i,L1]
        lib_2 <- combos[i,L2]
        overlap_donors <- intersect(pools[libraryBatch==lib_1]$individualID,
        pools[libraryBatch==lib_2]$individualID)
        data.table('LIB1'=lib_1, 'LIB2'=lib_2, 'overlap_donors'=paste0(overlap_donors, collapse=','))
    }
    saveRDS(o, file='overlap_donor_combos.RDS')
}

combos <- readRDS('overlap_donor_combos.RDS')
combos <- combos[overlap_donors != '']
combos[, pool_pair := paste0(LIB1, '_', LIB2)]
# Get uniquely identifying pairs
unique_pairs <- combos[! overlap_donors %like% ',']
non_unique_pairs <- combos[overlap_donors %like% ',']

recip_hits[, pool_pair := paste0(LIB1, '_', LIB2)]

setkey(unique_pairs, LIB1, LIB2, pool_pair)
setkey(recip_hits, LIB1, LIB2, pool_pair)
solved_reciprocal_matches <- merge(unique_pairs, recip_hits)

unique_pairs[pool_pair %in% recip_hits$pool_pair, 'solved' := TRUE]
unique_pairs[is.na(solved), solved := FALSE]

recip_hits <- merge(unique_pairs, recip_hits, by=c('LIB1','LIB2','pool_pair'))

# Prune unique_pairs to exclude solved combinations
unique_pairs <- unique_pairs[solved==FALSE]



# if a love triangle, "best match" forms a closed loop, "second best match" forms reverse direction loop
# if triangle with reciprocal best match, if third in trio is second best match, then removing one of the best match will result in 



# Pools VR336A,B and C all contain the same three donors: R4242008,R9419876,R4526434


# Generate table of expected trios (donors in exactly 3 pools)
combos2 <- copy(combos)
setnames(combos2, 'LIB2','LIB3')
setnames(combos2, 'LIB1','LIB2')
setkey(combos2, LIB2)
setkey(combos2, LIB2)
trios <- merge(combos, combos2, 'LIB2', allow.cartesian=T)[overlap_donors.x == overlap_donors.y]
trios[, 'overlap_donors.y' := NULL]
setnames(trios, 'overlap_donors.x', 'overlap_donors')
setcolorder(trios, c('LIB1','LIB2','LIB3','overlap_donors','pool_pair.x','pool_pair.y'))
trios[, c('pool_pair.x','pool_pair.y') := NULL]



# NOTE! remember VR336 libraries share the same trio:
# VR336A VR336B VR336C R4242008,R9419876,R4526434 VR336A_VR336B VR336B_VR336C



# Clever solution?
set(bestA, bestB, bestC, secondbestA, secondbestB, secondbestC) = set(A,B,C)


# Iterate over trios


getCombos <- function(set_of_three) {
    o <- foreach(L1=paste0(set_of_three[1], c('.0','.1','.2')), .combine='rbind') %do% {
            foreach(L2=paste0(set_of_three[2], c('.0','.1','.2')), .combine='rbind') %do% {
                foreach(L3=paste0(set_of_three[3], c('.0','.1','.2')), .combine='rbind') %do% {
                return(data.table(L1,L2,L3))
            }
        }
    }
    return(o)
}

get_triplet_scores <- function(triplet) {
    combo_trios <- getCombos(triplet)
    dat.sub <- dat[LIB1 %in% triplet & LIB2 %in% triplet]
    dat.sub[, rank := frank(-LOD_SCORE), by=LIBSUBSET1]
    setkey(dat.sub, LIBSUBSET1, LIBSUBSET2)
    o <- foreach(L1=combo_trios$L1, L2=combo_trios$L2, L3=combo_trios$L3, .combine='rbind') %do% {
        L1.1 <- dat.sub[list(L1)][rank==1]$LIBSUBSET2
        L1.1.LOD <- dat.sub[list(L1)][rank==1]$LOD_SCORE
        L1.2 <- dat.sub[list(L1)][rank==2]$LIBSUBSET2
        L1.2.LOD <- dat.sub[list(L1)][rank==2]$LOD_SCORE
        L2.1 <- dat.sub[list(L2)][rank==1]$LIBSUBSET2
        L2.1.LOD <- dat.sub[list(L2)][rank==1]$LOD_SCORE
        L2.2 <- dat.sub[list(L2)][rank==2]$LIBSUBSET2
        L2.2.LOD <- dat.sub[list(L2)][rank==2]$LOD_SCORE
        L3.1 <- dat.sub[list(L3)][rank==1]$LIBSUBSET2
        L3.1.LOD <- dat.sub[list(L3)][rank==1]$LOD_SCORE
        L3.2 <- dat.sub[list(L3)][rank==2]$LIBSUBSET2
        L3.2.LOD <- dat.sub[list(L3)][rank==2]$LOD_SCORE
        N <- length(unique(c(L1, L2, L3, L1.1, L1.2, L2.1, L2.2, L3.1, L3.2)))
        data.table('triplet'=paste0(triplet,collapse='_'), L1, L2, L3, L1.1,L1.1.LOD,L1.2,L1.2.LOD,L2.1,L2.1.LOD,L2.2,L2.2.LOD,L3.1,L3.1.LOD,L3.2,L3.2.LOD,N)
    }
    return(o)
}

unique_trios <- trios[! ( LIB1 %like% '[ABC]$' | LIB2 %like% '[ABC]$' | LIB3 %like% '[ABC]$') ]
o3 <- foreach(lib1=unique_trios$LIB1, lib2=unique_trios$LIB2, lib3=unique_trios$LIB3, donor=unique_trios$overlap_donors, .combine='rbind') %do% {
    o2 <- get_triplet_scores(c(lib1, lib2, lib3))
    o2[, 'donor' := donor]
    return(o2[])
}

o3[N==3]

unique(c(o3[N==3]$L1, o3[N==3]$L2, o3[N==3]$L3))


# 243 / 260 triplets have a unique set of three where best match is reciprocal
# 188 / 243 of said best-match-triplets have 1st and 2nd match LOD score > 0

o4 <- foreach(LOD_min=c(-500,-400,-300,-200,-125,-100,-75, -50, -25,0,25,50,100,150,200,250,300,350,400,450,500), .combine='rbind') %do% {
    data.table(LOD_min, n_hits=nrow(o3[L1.1.LOD > LOD_min & L2.1.LOD > LOD_min & L3.1.LOD > LOD_min & L1.2.LOD > LOD_min & L2.2.LOD > LOD_min & L3.2.LOD > LOD_min  & N==3]))
}

ggplot(o4, aes(x=LOD_min, y=n_hits)) + geom_point() + labs(x='Minimum LOD score required across triplet comparisons for 1st and 2nd best match', y='Trios (out of 260 trios) passing LOD minimum')

o.tmp <- o3[N==3][L1.1.LOD > 100][L2.1.LOD > 100][L3.1.LOD > 100][L1.2.LOD > 50][L2.2.LOD > 50][L3.2.LOD > 50]
length(c(o.tmp$L1, o.tmp$L2, o.tmp$L3))
length(unique(c(o.tmp$L1, o.tmp$L2, o.tmp$L3)))
# 546 combos

# Remove these 240 triplets and go for two-pool donors:

(c(o3[N==3]$L1, o3[N==3]$L2, o3[N==3]$L3))




# Generate table of expected doubles (donors in exactly 2 pools)
doubles <- copy(combos[overlap_donors %in% twopools$individualID])

# Get reciprocal best matches across doubles


# RESTART AFTER PRUNING OUT SOLVED PAIRS
dat <- dat[! LIBSUBSET1 %in% solved_subsets][! LIBSUBSET2 %in% solved_subsets]
dat1 <- unique(copy(dat[LOD_SCORE > 100]))

# Assign reciprocal best match with CheckFingerprints LOD score > 100
lib1s <- copy(dat1[dat1[, .I[which.max(LOD_SCORE)], by = LIBSUBSET1]$V1])
lib2s <- copy(dat1[dat1[, .I[which.max(LOD_SCORE)], by = LIBSUBSET2]$V1])


reciprocal_matches <- lib1s[subset_pair %in% intersect(lib1s$subset_pair, lib2s$subset_pair)]

setkey(unique_pairs, LIB1, LIB2, pool_pair)
setkey(reciprocal_matches, LIB1, LIB2, pool_pair)
solved_reciprocal_matches <- merge(unique_pairs, reciprocal_matches)

solved <- rbindlist(list(solved, solved_reciprocal_matches))
















# Remove two-pool donors from remaining data
combos[! overlap_donors %in% solved_two_pool_donors$overlap_donors]

# These pools only have a two donors left, find who it matches
lib1s <- lib1s[su
solved_two_pool_donors$pool_pair
```

# Run snakemake:

```bash
# note book version
#jupyter nbconvert --to notebook --execute 01_get_metadata.ipynb --output 01_result.ipynb

# python version
```
# 
```bash
wget https://github.com/brentp/somalier/files/4566475/sites.hg38.rna.vcf.gz
# ad0e523b19164b9af4dda86c90462f6a  sites.hg38.rna.vcf.gz

```
## Cellbender
Failed sample:
- `VR297-GEX` : Not enough cells. There were an estimated 2176 after cellranger
