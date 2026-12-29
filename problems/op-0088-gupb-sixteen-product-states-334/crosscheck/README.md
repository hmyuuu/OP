# Optional cross-check

`A.txt` lists the 25 class graphs (class count, weights, neighbour masks). `orders.txt` lists the row orders.
Arguments are shard number and shard count. The last number on each output line is the count at level 16. It is 0 for all 25 graphs.

~~~sh
clang++ -O3 -std=c++17 -o crosscheck crosscheck.cpp && ./crosscheck 0 1
~~~
