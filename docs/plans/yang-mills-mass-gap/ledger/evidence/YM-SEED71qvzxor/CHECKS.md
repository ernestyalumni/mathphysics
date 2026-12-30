# SEED71qvzxor directed control record

The design and source were committed together at 88713ab12 before execution. The one-core desktop claim and release are in the coordination log. The registered run used Python in isolated mode, nice 19, 256 MiB address space, and a 120-second wall limit. Exit status 0. Stderr was empty. Stdout SHA-256 including its final line feed is `e5a3bbeaa6e722f1301f95c94c900f326931afdf8b45561ff0ca625723f57a28`.

~~~text
p j M lower direct_lo direct_hi upper decision (millionths)
128 3 32 45095 48040 48041 48918 PASS
128 3 2^p 45095 1048040 1048041 1048918 PASS
128 4 32 15373 17183 17184 17695 PASS
128 4 2^p 15373 1017183 1017184 1017695 PASS
512 3 32 48610 49349 49350 49567 PASS
512 3 2^p 48610 1049349 1049350 1049567 PASS
512 4 32 17562 18030 18031 18160 PASS
512 4 2^p 17562 1018030 1018031 1018160 PASS
2048 3 32 49492 49677 49678 49732 PASS
2048 3 2^p 49492 1049677 1049678 1049732 PASS
2048 4 32 18126 18244 18245 18277 PASS
2048 4 2^p 18126 1018244 1018245 1018277 PASS
8192 3 32 49713 49759 49760 49774 PASS
8192 3 2^p 49713 1049759 1049760 1049774 PASS
8192 4 32 18268 18297 18298 18306 PASS
8192 4 2^p 18268 1018297 1018298 1018306 PASS
SUMMARY cases 16 failures 0
~~~

All sixteen author-side checks passed. For 32 extra levels the largest favorable upper endpoint is 0.018306 and the smallest adverse lower endpoint is 0.045095 after rounding outward. The eight large-multiplicity cases all have true count above 1. All their upper tests correctly withhold certification, even though the j=4 column moments still look favorable. The two middle entries are the direct reference interval.

This is a constructed matrix control of the inequalities in SEED71qvzxor §§2–3. It uses no Wilson observations. Independent reduction by a different model family was requested on local tracker 13 comment 3583 and is pending. No proof uses this run.
