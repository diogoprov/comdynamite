# Some tests draw a landscape before their own set.seed(), and the result of a few depends on
# it. With this seed, each run of the tests draws the same ones.
set.seed(20261225)
