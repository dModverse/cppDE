n <- blasThreads()
n
old <- blasThreads(1)
blasThreads()
if (!is.na(old)) blasThreads(old)
