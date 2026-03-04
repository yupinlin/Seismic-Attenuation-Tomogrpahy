#FLAGS = -Mextend -tp k8-64 -mcmodel=medium -O
FLAGS = -132 -g -debug -O -fpic -i_dynamic -mcmodel=large
LIB	= 
OBJ	= face_lift_sub.o
BIN	=
%:	%.f
	ifort $(FLAGS) face_lift_sub.f -c
	ifort $(FLAGS) $(OBJ) $< -o $*
