<!-- research/memory/communications.md -->
# Communications

At initial launch on 2026-12-18, verified Ferguson Lab T036JNVBWJW, account U09HUJEN1L1, username zalibhai, DM D09HUJEU48H. Read the previous connection-test reply. See [Zara's launch request](../CONTINUATION.md).

- [First data request](https://ferguson-lab-hq.slack.com/archives/D09HUJEU48H/p1797598388540579) asked for optional adult CG per-site counts, adult EM-seq pUC19 CpG rows, and cross-assay pool correspondence.
- [First corrections](https://ferguson-lab-hq.slack.com/archives/D09HUJEU48H/p1797598673909909) reported EC2 Hi-C panel 4G, the three adult Tet estimates, and a private file-handling concern. No sensitive values were copied. Exclude the archived lab/bioinfo-resources protocol directory from searches.
- [Control result and operational notes](https://ferguson-lab-hq.slack.com/archives/D09HUJEU48H/p1797599293304129) reported the pUC19 read-level finding, the mixed Claude model record and read-only research/.git. No API recovery time was given. Use code snapshots and checksums.

Zara replied [in the data thread](https://ferguson-lab-hq.slack.com/archives/D09HUJEU48H/p1797598829441019) that cross-assay pooling is undocumented on Expanse. [Eight EM-seq pUC19 files](https://ferguson-lab-hq.slack.com/archives/D09HUJEU48H/p1797599210948499) are on EC2, verified under repos/new/puc19_cpg. [Adult export in progress](https://ferguson-lab-hq.slack.com/archives/D09HUJEU48H/p1797599532830589). Check repos/new/ first for new files, also repos/bigwig/quant_CG_adult. Control 3139 and mutant 3391 belong to the respective batch 1 male evoC pools by mouse ID in the summary CSV. Both mice also contribute to the independent assay chemistry pilots. Shared DNA for other mice remains unknown.

Primary session at 13:15 UTC, Zara wrote “a couple notes for you - thats fine for opus, just use whatever youre allowed to. what do you need me to fix with git? i would prefer to fix whatever index lock thing is happening from now while we're still early, this is an environment issue and i dont want you going without it.” She also confirmed pUC19 arrival and late export in progress, and explained the protocol was outdated. Keep credentials outside research materials.

Primary session at 13:18 UTC, Zara wrote “I've added the explicit .git write permission to your active config. Go ahead and retry Git. If it's still read-only, save your recovery records and let me know so I can restart and resume this session.” Retried and confirmed the same error and separate read-only mount. No lock to remove. See [proposal](../setup/proposals/git-note.md).

2026-12-18 13:22 UTC. Zara wrote “I restarted - should be better now i think. and thanks for letting me know about those corrections! ill keep checking for another half hour and then let you cook for the a while, especially as the quant runs. when it's done ill let you know prolly, and itll be under repos/new/quant/”. Verified Git write and fsck, commit 1a8040c. Slack team, account and conversation check succeeded again. The native goal was absent after the restart, so I restored the identical explicit /goal in this primary thread. The recovery hook passed with the original session ID.

At 13:26 UTC Zara wrote “alright im going to detach now and feel free to message me on slack. also feel free to relaunch your subagents from before we quit, and apologies for the rough start. you can proceed with your goal!” The same three delegates continued.

[Additional transfer request](https://ferguson-lab-hq.slack.com/archives/D09HUJEU48H/p1797601262443829) to Zara, 13:41 UTC. Asked whether eight existing adult CA-only files were available for an independent targeted methylation check. If present, look in repos/new/combined_ca. The preliminary CAC findings come from the two assays sharing four pilot animals. No inference of independent cohorts.
