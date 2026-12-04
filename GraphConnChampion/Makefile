#
# Makefile
# by: Shahriar Pourazin
# Date: 27 November 2026
#
# Create msglist.txt and adjacents.txt
#
all: msglist.txt adjacents.txt

msglist.txt: msglist.c graphconf.h
	cc -o msglist msglist.c; ./msglist > msglist.txt

adjacents.txt: adjacents.c graphconf.h
	cc -o adjacents adjacents.c; ./adjacents > adjacents.txt

clean:
	rm -rf adjacents msglist adjacents.txt msglist.txt
