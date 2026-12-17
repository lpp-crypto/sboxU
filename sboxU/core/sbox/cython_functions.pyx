from sboxU.core.f2functions cimport *
from sboxU.core.f2functions import ffe_to_int, to_bin, from_bin, i2f_and_f2i, casts_from_field

from typing import Union

from sage.all import Integer as sage_Integer
from sage.all import ceil, floor

from libcpp.memory cimport unique_ptr, make_unique
from libcpp.utility cimport move
from cython.operator cimport dereference

# imports needed to test the input type in the get_sbox factory
from sage.all import Polynomial 
from sage.crypto.sboxes import SBox as sage_SBox
from sage.crypto.sboxes import sboxes as literature_sboxes
from sage.rings.polynomial.multi_polynomial_element import MPolynomial
from sage.rings.finite_rings.integer_mod import IntegerMod_int


# !SECTION! Helpers


# !SUBSECTION! Functions

cdef cpp_S_box pyx_add_sboxes(cpp_S_box s, cpp_S_box t):
    """A wrapper for the cpp_S_box overloaded operator +."""
    return s.add(t)

cdef cpp_S_box pyx_mul_sboxes(cpp_S_box s, cpp_S_box t):
    """A wrapper for the cpp_S_box overloaded operator *."""
    return s.mul(t)

cdef cpp_S_box pyx_concat_sboxes(cpp_S_box s, cpp_S_box t):
    """A wrapper for the cpp_S_box overloaded operator |."""
    return s.concat(t)


def new_sbox_name() -> bytes:
    """Returns a unique name that can be given to an S-box.

    It uses the module variable `sboxU_SBOXES_COUNTER` to achieve this goal by incrementing it each time it is used.

    Returns:
        A bytearray corresponding to the next unique S_box name.

    # !TODO! factor out this function in the F2Transform class 

    """
    global sboxU_SBOXES_COUNTER
    result = bytes("S_{}".format(sboxU_SBOXES_COUNTER).encode("UTF-8"))
    sboxU_SBOXES_COUNTER += 1
    return result


# !SUBSECTION! Simple wrappers

def inverse(s):
    """Compositional inversion.
    
    Args:
        - s: an S_boxable object.

    Returns:
        An S_box object corresponding to the compositional inverse of s.
    """
    if isinstance(s, (S_box)):
        return s.inverse()
    else:        
        sb = get_sbox(s)
        return sb.inverse()


def is_permutation(s):
    """Returns True if and only if `s` is an S_boxable object corresponding to a bijective function.

    Args:
        - s: an S_boxable object

    Returns:
        True if and only if s corresponds to a bijection.
    """
    if isinstance(s, (S_box)):
        return s.is_invertible()
    else:        
        sb = get_sbox(s)
        return sb.is_invertible()
    

    
# !SUBSECTION! Global variables 

# global variable used to give unique names to S-boxes
cdef BinWord sboxU_SBOXES_COUNTER = 0


# !SECTION! The S_box class

cdef class S_box(F2Transformation):
    # "cdef" attributes are declared in the .pxd file
    """The S_box class stores the lookup table of an vectorial boolean function, and provides useful methods to interact with it.

    
    Objects of this class should be initialized using the :py:func:get_sbox function.

    """
    
    # !SUBSECTION! Initialization and destruction

 
    def __init__(self, name=None, input_casts : list=[], output_casts: list=[]):
        super().__init__(name, input_casts, output_casts)


        
    # !SUBSECTION! Python built-in methods
    
    def __add__(S_box self, _s) -> S_box:
        """Addition in F_2 (i.e., XOR).

        Args:
            _s: the S_box to add to the current one. Must be an S_boxable type.
        
        Returns:
            An `S_box` instance whose output is the XOR of `self` and `_s`. 
        """
        s = get_sbox(_s)
        if len(s) != len(self):
            raise Exception("Trying to add S_boxes of different lengths:\n{}\n{}".format(self, s))
        name = self.name + b"+" + s.name
        result = S_box(name)
        (<S_box>result).set_inner_sbox(pyx_add_sboxes(dereference(self.cpp_sb),
                                                      dereference((<S_box>s).cpp_sb)))
        return result


    def __eq__(self, sb) -> bool:
        if sb == None or sb == False:
            return False
        else:
            s = get_sbox(sb)
            if len(s) != dereference(self.cpp_sb).size():
                return False
            else:
                for x in self.input_space():
                    if s[x] != self[x]:
                        return False
            return True
    

    def __ne__(self, s) -> bool:
        return not self.__eq__(s)

    def __lt__(self,s) -> bool:
        if (self.get_input_length()!= s.get_input_length()):
            raise Exception("Trying to compare two Sboxes that have different input lengths")
        elif (self.get_output_length()!= s.get_output_length()):
            raise Exception("Trying to compare two Sboxes that have different output lengths")
        else: 
            x=0
            while x < self.input_space_size() and self[x]==s[x]:
                x+=1
            return (x < self.input_space_size()) and (self[x] < s[x])
    
    def __le__(self,s) -> bool :
        return self.__eq__(s) or self.__lt__(s)
    
    def __gt__(self,s) -> bool :
        return s.__lt__(self)
    
    def __ge__(self,s) -> bool :
        return s.__le__(self)

        
    def __getitem__(self, BinWord x) -> BinWord:
        """Querying the S-box on a specific integer.
        
        Args:
            x: an integer whose binary representation corresponds to the input on which to query the S-box.
        
        Returns:
            The result of calling this S-box on the input of `x`.
        """
        return dereference(self.cpp_sb).brackets(x)


    def __len__(self) -> int:
        """Returns:
            The number of entries in the lookup table of this S_box.
        """
        return dereference(self.cpp_sb).size()

    
    def __str__(self) -> str:
        return dereference(self.cpp_sb).content_string_repr().decode("UTF-8")
  
    def __repr__(self) -> str:
        return "get_sbox({}, name={})".format(str(self), self.name)
        
    def __rich__(self) -> str:
        if self.get_input_length() == 0:
            return "[bold][[/] [red]∅[/] [bold]][/]"
        else:
            result = "([bold blue]{:2d}[/],[bold bright_black]{:2d}[/]) [bright_black]{}[/]\n".format(
                self.get_input_length(),
                self.get_output_length(),
                self.name.decode("UTF-8"),
            )
            # first row
            if self.get_input_length() <= 4:
                n_cols = 2**self.get_input_length()
                n_rows = 1
            else:
                n_cols = 16
                n_rows = 2**(self.get_input_length() - 4)
            word_size = max(int(ceil(self.get_output_length() / 4)), 2)
            word_format = " {:" + str(word_size) + "x}"
            result += "     [black]"
            for x in range(0, n_cols):
                result += " " * (word_size-2) + " •{:x}".format(x)
            result += "[/]\n"
            # actual rows
            for i in range(0, n_rows):
                result += "[{}]  {:2x}•".format(
                    "black" if i % 2 == 0 else "blue",
                    i
                )
                
                for j in range(0, n_cols):
                    result += word_format.format(
                        dereference(self.cpp_sb).brackets(i*n_cols + j)
                    )
                result += "[/]\n"
            return result
            

    
    def __iter__(self) -> BinWord:
        for x in self.input_space():
            yield self[x]

    
    def __hash__(self):
        return hash(self.to_bytes())


    def __pow__(self, d, modulo) -> S_box:
        """Composing the S_box with itself (or with its inverse).

        Args:
            d: the number of times that the function should be iterated.

        Returns:
            If `d` is equal to 0, returns the identity S_Box. If it is a positive integer, returns the S_box corresponding to d iterations of the current S_box. If it is negative, does the same but for its inverse (throws an exception if the S_box is not invertible).
        
        The `modulo` argument is needed by the python syntax for the __pow__ function. An error will be thrown if it is set.
        """
        if modulo != None:
            raise NotImplementedError("why are you using a modulo (second pow argument) here?")
        elif d == 0:
            return identity_S_box(len(self))
        elif d == 1:
            return self
        elif d == -1:
            return self.inverse()
        else:
            result = S_box(name=self.name + b"**" + str(d).encode("UTF-8"))
            (<S_box>result).set_inner_sbox(cpp_S_box(<std_vector[BinWord]> list(self.input_space())))
            if d >= 0:
                for i in range(0, d):
                    (<S_box>result).set_inner_sbox(pyx_mul_sboxes(dereference((<S_box>self).cpp_sb),
                                                                  dereference((<S_box>result).cpp_sb)))
                return result
            elif self.is_invertible():
                inv = self.inverse()
                for i in range(0, -d):
                    (<S_box>result).set_inner_sbox(pyx_mul_sboxes(dereference((<S_box>inv).cpp_sb),
                                                                  dereference((<S_box>result).cpp_sb)))
                return result
            else:
                raise Exception("Trying to compute the negative power of a non-bijective function")


    def __lmul__(self):
        raise NotImplementedError("Only right composition is implemented for objects of class S_box")

    
    def __mul__(S_box self, _s) -> S_box:
        """The composition operator.

        Args:
            _s: an S_boxable object with which the current S_box must be right-composed.

        Returns:
            An S_box corresponding to the function "F o _s", where F is the current S-box, and _s is the input to the function.
        """
        s = get_sbox(_s)
        if self.get_input_length() != s.get_output_length():
            raise Exception("Trying to compose S_boxes of incompatible lengths:\n{}\n{}".format(self, s))
        name = (self.name.decode("UTF-8") + "◦" + s.name.decode("UTF-8")).encode("UTF-8")
        result = S_box(name)
        (<S_box>result).set_inner_sbox(pyx_mul_sboxes(dereference(self.cpp_sb),
                                                      dereference((<S_box>s).cpp_sb)))
        return result

    def __or__(S_box self, _s) -> S_box : 
        """The concatenation operator.

        Args:
            _s: an S_boxable object.

        Returns:
            An S_box corresponding to the function "F | _s", where F is the current S-box, and _s is the input to the function.
        """
        s = get_sbox(_s)
        name = self.name + "|".encode("UTF-8") + s.name
        result = S_box(name)
        (<S_box>result).set_inner_sbox(pyx_concat_sboxes(dereference(self.cpp_sb),
                                                      dereference((<S_box>s).cpp_sb)))
        return result


    
    # !SUBSECTION! Functions dealing with input/output sizes

    
    def get_input_length(self) -> int:
        return dereference(self.cpp_sb).get_input_length()

    
    def input_space_size(self) -> int:
        return dereference(self.cpp_sb).input_space_size()


    def input_space(self):
        return range(0, dereference(self.cpp_sb).input_space_size())

    
    def get_output_length(self) -> int:
        return dereference(self.cpp_sb).get_output_length()


    def output_space_size(self) -> int:
        return dereference(self.cpp_sb).output_space_size()

    
    def output_space(self):
        return range(0, dereference(self.cpp_sb).output_space_size())

    
    # !SUBSECTION! Basic accessors
    
    def lut(self) -> list:
        return dereference(self.cpp_sb).get_lut()


    cdef set_inner_sbox(S_box self, cpp_S_box s):
        self.cpp_sb = make_unique[cpp_S_box](s)

    
    def to_bytes(self) -> bytes:
        return bytes(dereference(self.cpp_sb).to_bytes())


    
    # !SUBSUBSECTION! Components and coordinates
    
    def coordinate(S_box self, BinWord i) -> S_box:
        """Args:
            i: the index of the coordinate, where 0 is the bit of lowest weight.
        
        Returns:
            An S_box instance mapping n bits to 1 corresponding to the i-th coordinate of S.
        
        """
        assert i < dereference(self.cpp_sb).get_output_length()
        result = S_box(name=self.name + ("_{:x}".format(i)).encode("UTF-8"))
        result.set_inner_sbox(dereference(self.cpp_sb).coordinate(<BinWord>i))
        return result
    
    
    def component(S_box self, BinWord a) -> S_box:
        """Returns:
            An S_box instance mapping n bits to 1 corresponding to the component x \mapsto S(x) \cdot a, where \cdot is the standard scalar product.
        
        """
        result = S_box(name=self.name + ("•{:x}".format(a)).encode("UTF-8"))
        result.set_inner_sbox(dereference(self.cpp_sb).component(<BinWord>a))
        return result
        

    # !SUBSUBSECTION! Derivatives

    def derivative(S_box self, BinWord delta) -> S_box:
        """Returns:
            An S_box of the same dimension as S corresponding to its derivative in the direction delta, i.e. x \mapsto S(x+delta)+S(x).
        
        """
        result = S_box(name=("Δ_{:x} ".format(delta)).encode("UTF-8") + self.name)
        result.set_inner_sbox(dereference(self.cpp_sb).derivative(<BinWord>delta))
        return result
        
    
    
    # !SUBSECTION! Function composition

    def is_invertible(self) -> bool:
        """Returns:
            True if the current S_box is a bijection, False otherwise.
        """
        return dereference(self.cpp_sb).is_invertible()

    
    def inverse(self) -> S_box | Exception:
        """Returns:
            An S_box instance corresponding to the compositional inverse of the current S_box.

        If the current S_box is not invertible, will probably crash.
        """
        if self.is_invertible():
            name = self.name + b"^-1"
            result = S_box(name=name) 
            (<S_box>result).set_inner_sbox(dereference(self.cpp_sb).inverse())
            return result
        else:
            raise Exception("Trying to invert non-invertible S-box")


    


        
# !SECTION! The S_box_fp class

cdef class S_box_fp:
    
    # !SUBSECTION! Initialization
    def __cinit__(S_box_fp self):
        self.cpp_sb = make_unique[cpp_S_box_fp]()

    def __init__(S_box_fp self, name=None):
        self.rename(name)

    # !SUBSECTION! Dealing with basic attributes

    def rename(S_box_fp self, name):
        """Changes the name of the S-box.

        Args:
            name: the new name. If None, a unique name is generated
                automatically; otherwise it must be a bytes or str object.

        Raises:
            NotImplemented: if `name` is neither None, bytes nor str.
        """
        if name == None:
            self.cpp_name = new_sbox_name()
        elif isinstance(name, bytes):
            self.cpp_name = name
        elif isinstance(name, str):
            self.cpp_name = name.encode("UTF-8")
        else:
            raise NotImplementedError("trying to give invalid name to S_box: {}".format(name))
        
        

    # !SUBSECTION! Python built-in methods

    def __add__(S_box_fp self, S_box_fp _s):
        """Pointwise addition in F_p (i.e., modular addition mod p).

        Args:
            _s: the S_box to add to the current one. Must be an S_boxable type.

        Returns:
            An `S_box_fp` instance whose output is the modular addition of `self` and `_s`.

        """
        s = get_sbox(_s)
        if len(s) != len(self):
            raise Exception("Trying to add S_boxes of different lengths:\n{}\n{}".format(self,s))
        name = self.get_name() + b"+" + s.get_name()
        result = S_box_fp(name)
        (<S_box_fp>result).set_inner_sbox(dereference((<S_box_fp>self).cpp_sb)+dereference((<S_box_fp>s).cpp_sb))
        return result


    def __sub__(S_box_fp self, S_box_fp _s):
        """Pointwise subtraction in F_p (i.e., modular subtraction mod p).

        Args:
            _s: the S_box to subtract from the current one. Must share
                the same characteristic, input size and output size.

        Returns:
            An `S_box_fp` instance whose output, on every input `x`, is
            `self[x] - _s[x]` reduced coordinate-wise modulo p.
        """
        s = get_sbox(_s)
        if len(s) != len(self):
            raise Exception("Trying to subtract S_boxes of different lengths:\n{}\n{}".format(self,s))
        name = self.get_name() + b"-" + s.get_name()
        result = S_box_fp(name)
        (<S_box_fp>result).set_inner_sbox(dereference((<S_box_fp>self).cpp_sb)-dereference((<S_box_fp>s).cpp_sb))
        return result


    def __mul__(S_box_fp self, S_box_fp _s):
        """Composition of S-Boxes in F_p

        Args:
            _s (_type_): the S_box to be composed to the right to the current one. Output size and input size must match.
        
        Returns:
            An `S_box_fp` instance whose output is the composition of `self`and `_s`.
        """      
        s = get_sbox(_s)
        name = self.get_name() + "◦".encode("UTF-8") + s.get_name()
        result = S_box_fp(name)
        (<S_box_fp>result).set_inner_sbox(dereference((<S_box_fp>self).cpp_sb)*dereference((<S_box_fp>s).cpp_sb))
        return result


    def __eq__(S_box_fp self, S_box_fp other) -> bool:
        """Tests equality with another S-box over F_p.

        Args:
            other: an S_box_fp instance, or any S_boxable object that can
                be turned into one via `get_sbox`.

        Returns:
            True if and only if `other` is an S-box over the same field,
            with the same input and output sizes and the same lookup table.
        """
        if not isinstance(other, S_box_fp):
            try:
                other = get_sbox(other)
            except Exception:
                return False
        if not isinstance(other, S_box_fp):
            return False
        return dereference(self.cpp_sb) == dereference((<S_box_fp>other).cpp_sb)


    def __ne__(S_box_fp self, other) -> bool:
        return not self.__eq__(other)


    def __iter__(S_box_fp self) -> FpWord:
        """Iterates over the outputs of the S-box.

        Yields:
            The output (an FpWord) on each element of the input space,
            in increasing order of the integer representation of the input.
        """
        for x in self.get_input_space():
            yield self[x]

    def __hash__(self):
        """Returns:
            A hash of the S-box, derived from its byte serialization.
        """
        return hash(self.to_bytes())


    def __pow__(S_box_fp self, int d, modulo) -> S_box_fp :
        """Composing the S_box with itself (or with its inverse).

        Args:
            d: the number of times that the function should be iterated.

        Returns:
            If `d` is equal to 0, returns the identity S_Box. If it is a positive integer, returns the S_box corresponding to d iterations of the current S_box. If it is negative, does the same but for its inverse (throws an exception if the S_box is not invertible).
        
        The `modulo` argument is needed by the python syntax for the __pow__ function. An error will be thrown if it is set.
        """
        cdef cpp_S_box_fp temp
        cdef cpp_S_box_fp inv

        if modulo != None:
            raise NotImplementedError("why are you using a modulo (second pow argument) here?")
        if self.get_input_size() != self.get_output_size():
            raise Exception(f"Can not compose the SBox {self} with itself : its input size is :\
             {self.get_input_size()} which is not equal to its output size : {self.get_output_size()}")
        elif d == 0:
            return self.identity_S_box(self.get_input_size(),self.get_p())
        elif d == 1:
            return self
        elif d == -1:
            return self.inverse()
        else:
            result = S_box_fp(name=self.get_name() + b"**" + str(d).encode("UTF-8"))
            if d >= 0:
                temp = dereference(self.cpp_sb)
                for i in range(0, d-1):
                    temp = temp*dereference(self.cpp_sb)
                <S_box_fp>result.set_inner_sbox(temp)
                return result
            elif self.is_invertible():
                temp = dereference(self.cpp_sb).get_inverse()
                inv = dereference(self.cpp_sb).get_inverse()
                for i in range(1, -d):
                    temp = temp*inv
                <S_box_fp>result.set_inner_sbox(temp)
                return result
            else:
                raise Exception("Trying to compute the negative power of a non-bijective function")


    def __getitem__(S_box_fp self, FpWord x) -> FpWord :
        """Querying the S-box on a specific input.

        Args:
            x (FpWord): a vector of integers representing where the S-box is queried.

        Returns:
            The result of calling this S-box on the input of `x`.
        """      
        return dereference(self.cpp_sb)[x]

    def __len__(S_box_fp self) -> int :
        """Returns:
            The number of entries in the lookup table of this S_box.
        """        
        return self.get_input_space_size()

    def __str__(S_box_fp self) -> str :
        """Returns:
            A human-readable representation of the lookup table, as a
            list of lists in base p (little-endian), e.g.
            '[[0,1],[1,0],...]'.
        """
        return dereference(self.cpp_sb).content_string_repr().decode("UTF-8")

    # !SUBSECTION! Getters dealing with the underlying cpp object

    def get_p(S_box_fp self) -> int :
        """Returns:
            The characteristic p of the field over which this S-box is defined.
        """
        return dereference(self.cpp_sb).get_p()

    def get_input_size(S_box_fp self) -> int :
        """Returns:
            The number t of input coordinates, i.e. the input is an element of F_p^t.
        """
        return dereference(self.cpp_sb).get_input_size()

    def get_output_size(S_box_fp self) -> int :
        """Returns:
            The number u of output coordinates, i.e. the output is an element of F_p^u.
        """
        return dereference(self.cpp_sb).get_output_size()

    def get_input_space_size(S_box_fp self) -> int :
        """Returns:
            The cardinality p^t of the input space.
        """
        return pow(self.get_p(),self.get_input_size())

    def get_output_space_size(S_box_fp self) -> int :
        """Returns:
            The cardinality p^u of the output space.
        """
        return pow(self.get_p(),self.get_output_size())

    def get_input_space(S_box_fp self) -> std_vector[FpWord] :
        """Returns:
            The list of every element of the input space, each given as
            its base-p decomposition (an FpWord, little-endian), in
            increasing order of integer representation.
        """
        return dereference(self.cpp_sb).get_input_space()

    def get_output_space(S_box_fp self) -> std_vector[FpWord] :
        """Returns:
            The list of every element of the output space, each given as
            its base-p decomposition (an FpWord, little-endian), in
            increasing order of integer representation.
        """
        return dereference(self.cpp_sb).get_output_space()

    def get_name(S_box_fp self) -> string :
        """Returns:
            The name of this S-box, as a bytes object.
        """
        return self.cpp_name

    def get_lut(S_box_fp self) -> std_vector[FpWord]:
        """Returns:
            The lookup table, as a list of FpWord, where entry i is the
            output (a base-p vector) on the input whose integer
            representation is i.
        """
        return dereference(self.cpp_sb).get_lut()

    def get_powers_in(S_box_fp self) -> list:
        return list(dereference(self.cpp_sb).get_powers_in())

    def get_powers_out(S_box_fp self) -> list:
        return list(dereference(self.cpp_sb).get_powers_out())

    @staticmethod
    def vec_to_int(FpWord v, std_vector[cpp_Integer] powers) -> int:
        return cpp_S_box_fp.vec_to_int(v, powers)

    @staticmethod
    def int_to_vec(cpp_Integer i, std_vector[FpWord] lookup) -> list:
        return list(cpp_S_box_fp.int_to_vec(i, lookup))

    def to_bytes(S_box_fp self) -> bytes:
        """Serializes the S-box to a bytes object.

        The result is self-describing: it encodes the characteristic,
        the output size, the number of lookup-table entries and the
        table itself, so that the S-box can be reconstructed from it.

        Returns:
            A bytes object encoding this S-box.
        """
        return bytes(dereference(self.cpp_sb).to_bytes())

    cdef set_inner_sbox(S_box_fp self, cpp_S_box_fp s):
        """
        Assigns a cpp_S_box_fp object into the Python wrapper, moving it safely.
        """
        self.cpp_sb = make_unique[cpp_S_box_fp](s)

    # !SUBSECTION! Functions from the SBox

    @staticmethod
    def identity_S_box(cpp_Integer input_size, cpp_Integer p) -> S_box_fp :
        """Builds the identity S-box over F_p^t.

        Args:
            input_size: the number t of coordinates, i.e. the S-box maps
                F_p^t to itself.
            p: the characteristic of the field.

        Returns:
            An S_box_fp instance mapping every x to itself.
        """
        name = f"Id_{int(input_size)} over F_{int(p)}"
        result = S_box_fp(name=name)
        cdef std_vector[FpWord] lut = cpp_S_box_fp.build_input_space(p,input_size)
        (<S_box_fp>result).set_inner_sbox(cpp_S_box_fp(p,lut))
        return result

    def coordinate(S_box_fp self, BinWord i) -> S_box_fp :
        """Args:
            i: the index of the coordinate, where 0 is the Fp word of lowest weight.
        
        Returns:
            An S_box instance mapping n Fp words to 1 corresponding to the i-th coordinate of S.
        
        """
        assert i < self.get_output_size()
        name = self.cpp_name + ("_{:x}".format(i)).encode("UTF-8")
        result = S_box_fp(name=name)
        (<S_box_fp>result).set_inner_sbox((dereference(self.cpp_sb).coordinate(<BinWord>i)))
        return result

    def component(S_box_fp self, FpWord a) -> S_box_fp :
        """Computes a component of the S-box.

        Args:
            a: the linear combination of output coordinates, as an F_p
                vector (FpWord) of length equal to the output size.

        Returns:
            An S_box_fp instance, with a single output coordinate, equal
            to x -> a . S(x) mod p, where '.' is the scalar product over F_p.
        """
        name = self.cpp_name + ("•{}".format(list(a))).encode("UTF-8")
        result = S_box_fp(name=name)
        (<S_box_fp>result).set_inner_sbox(dereference(self.cpp_sb).component(a))
        return result

    def derivative(S_box_fp self, FpWord delta) -> S_box_fp :
        """Computes the derivative of the S-box in a given direction.

        Args:
            delta: the direction of derivation, as an F_p vector (FpWord).

        Returns:
            An S_box_fp instance equal to x -> S(x + delta) - S(x), where
            the addition of delta and the subtraction of the outputs are
            both done coordinate-wise modulo p.
        """
        cdef cpp_S_box_fp cpp_sbox = dereference(self.cpp_sb)
        result = S_box_fp(name=("Δ_{:x} ".format(cpp_sbox.vec_to_int(delta,cpp_sbox.get_powers_in())).encode("UTF-8")+ self.get_name()))
        (<S_box_fp>result).set_inner_sbox(dereference(self.cpp_sb).derivative(delta))
        return (<S_box_fp>result)

    def is_invertible(self) -> bool:
        """Returns:
            True if the current S_box is a bijection, False otherwise.
        """
        return dereference(self.cpp_sb).is_invertible()

    
    def inverse(self) -> S_box_fp:
        """Returns:
            An S_box instance corresponding to the compositional inverse of the current S_box.
        If the current S_box is not invertible, will throw an error.
        """
        if not self.is_invertible():
            raise Exception(f"SBox {self}\n is not invertible, can not invert it")
        name = self.get_name() + b"^-1"
        result = S_box_fp(name=name)
        (<S_box_fp>result).set_inner_sbox(<cpp_S_box_fp>(dereference(self.cpp_sb).get_inverse()))
        return result


    
# !SECTION! Generating S-boxes


def identity_S_box(length) -> S_box:
    """Returns an S_box instance corresponding to the identity
    function, i.e. the one mapping x to itself.

    """
    return get_sbox(list(range(0, length)))


# !SUBSECTION! Basic factories

def get_Sbox_from_lut(s : list, name, input_casts : list, output_casts: list) -> S_box | S_box_fp:
    
    if len(s) % 2 == 0:
        # case of F_2
        result = S_box(name=name,
                       input_casts=input_casts,
                       output_casts=output_casts)
        (<S_box>result).set_inner_sbox(cpp_S_box(<std_vector[BinWord]>s))
        return result
    else:
        # case of F_p
        if isinstance(s[0], (list)): # case of a lookup table. The only supported type is a list of list of IntegerMod_int, 
        # each s[i][j] being the value of the j-th branch on input i
            if not isinstance(s[0][0], (IntegerMod_int)):
                raise TypeError(
                    """If the characteristic is odd and the SBox is passed as a look-up-table,
                the look-up-table entries need to be a list of list of sage.rings.finite_rings.integer_mod.IntegerMod_int,
                each entry of the list being one output branch""")
            result = S_box_fp(name=name)
            p = s[0][0].parent().cardinality()
            s_conv = [[int(x) for x in y] for y in s]
            (<S_box_fp>result).set_inner_sbox(cpp_S_box_fp(<cpp_Integer>p,<std_vector[FpWord]>s_conv))  
            return result      
        else:
            raise NotImplementedError("can't turn list of objects of type '{}' into an S_box".format(type(s[0])))   
    
        


def get_Sbox_from_bytes(s : bytes | bytearray, name, input_casts : list, output_casts: list) -> S_box | S_box_fp:
    # A leading zero byte marks the F_p serialization (an F_2 byte array
    # starts with an output bit-length, which is never zero).
    if len(s) > 0 and s[0] == 0:
        result = S_box_fp(name=name)
        (<S_box_fp>result).set_inner_sbox(cpp_S_box_fp(<Bytearray>s))
        return result
    result = S_box(name=name,
                   input_casts=input_casts,
                   output_casts=output_casts)
    (<S_box>result).set_inner_sbox(cpp_S_box(<Bytearray>s))
    return result


def get_Sbox_from_multivariate_polynomials(s : list, name, input_casts : list, output_casts: list) -> S_box | S_box_fp:
    cdef std_vector[FpWord] input_space
    cdef std_vector[FpWord] lut_cpp
    cdef FpWord out
    
    n_vars = len(s[0].parent().gens())
    p = int((s[0].parent().base_ring().cardinality()))    
    if p%2 == 0:
        result = S_box(name=name,
                   input_casts=input_casts,
                   output_casts=output_casts)
        # ANF over F2
        lut = [0 for x in range(0, 2**n_vars)]
        for x in range(0, len(lut)):
            # duplicating the code from ..anf to prevent cross dependencies
            x_bin = to_bin(x, n_vars)
            y = 0
            for i in range(0, len(s)):
                y = (<BinWord>(s[i](x_bin)) << i) | y
            lut[x] = y
        (<S_box>result).set_inner_sbox(cpp_S_box(<std_vector[BinWord]>lut))
        return result
    else:
        result = S_box_fp(name=name)
        # ANF over Fp
        lut_cpp = std_vector[FpWord]()
        input_space = cpp_S_box_fp.build_input_space(<cpp_Integer>p,<cpp_Integer>n_vars)
        for x in range(0, p**n_vars):
            out = FpWord()
            x_vec = list(cpp_S_box_fp.int_to_vec(x, input_space))
            for i in range(len(s)):
                out.push_back(int(s[i](x_vec)))
            lut_cpp.push_back(out)
        (<S_box_fp>result).set_inner_sbox(cpp_S_box_fp(<cpp_Integer>p,lut_cpp))
        return result

    
def get_Sbox_from_sage_SBox(s : sage_SBox, name, input_casts : list, output_casts: list) -> S_box:
    result = S_box(name=name,
                   input_casts=input_casts,
                   output_casts=output_casts)
    (<S_box>result).set_inner_sbox(cpp_S_box(<std_vector[BinWord]>list(s)))
    return result


# def get_Sbox_from_F2AffineMap(s : F2AffineMap, name, input_casts : list, output_casts: list) -> S_box:
#     result = S_box(name=name,
#                    input_casts=input_casts,
#                    output_casts=output_casts)
#     (<S_box>result).set_inner_sbox(dereference((<F2AffineMap>s).cpp_map).get_cpp_S_box())
#     return result


def get_Sbox_from_univariate_polynomial(s : Polynomial, name, input_casts : list, output_casts: list) -> S_box | S_box_fp:
    result = S_box(name=name,
                   input_casts=input_casts,
                   output_casts=output_casts)
    field = s.base_ring()
    if field.characteristic() == 2:
        n = field.degree()
        i2f, f2i = i2f_and_f2i(field)
        lut = [f2i(s(i2f(x))) for x in range(0, 2**n)]
        c_in, c_out = casts_from_field(field)
        result.attach_casts_pair(c_in, c_out)
        (<S_box>result).set_inner_sbox(cpp_S_box(<std_vector[BinWord]>lut))
        return result
    else:
        p = field.characteristic()
        n = field.degree()
        alpha = field.gen()
        input_space = cpp_S_box_fp.build_input_space(<cpp_Integer>p, <cpp_Integer>n)
        lut_cpp = std_vector[FpWord]()
        for x_int in range(p**n):
            x_vec = list(cpp_S_box_fp.int_to_vec(x_int, input_space))
            x_field = sum((field(x_vec[j]) * alpha**j for j in range(n)), field(0))
            y_field = s(x_field)
            out = FpWord()
            for c in y_field.polynomial().padded_list(n):
                out.push_back(int(c))
            lut_cpp.push_back(out)
        result_fp = S_box_fp(name=name)
        (<S_box_fp>result_fp).set_inner_sbox(cpp_S_box_fp(<cpp_Integer>p, lut_cpp))
        return result_fp



def get_Sbox_from_list(s : list, name, input_casts : list, output_casts : list) -> S_box | S_box_fp:
    if len(s) == 0:
        raise NotImplementedError("Cannot turn a list of length zero into an SBox")

    elif isinstance(s[0], (MPolynomial)):
        # case of an ANF
        return get_Sbox_from_multivariate_polynomials(s, name, input_casts, output_casts)

    elif isinstance(s[0], (int, sage_Integer, list)):
        # case of a LUT
        return get_Sbox_from_lut(s, name, input_casts, output_casts)

def get_Sbox_from_string(key : str, name, input_casts : list, output_casts: list) -> S_box | S_box_fp:
    if name == None:
        name = key
    if key in literature_sboxes:
        return get_Sbox_from_sage_SBox(literature_sboxes[key], name, [], [])
    # !TODO! beter handling of upper/lower case
    else:
        raise Exception("Couldn't figure out what the string meant")



# !SUBSECTION! Main factory


SBOXU_TYPE_TO_FACTORY = {
    sage_SBox    : get_Sbox_from_sage_SBox,
    list         : get_Sbox_from_list,
    bytes        : get_Sbox_from_bytes,
    bytearray    : get_Sbox_from_bytes,
    str          : get_Sbox_from_string,
    Polynomial   : get_Sbox_from_univariate_polynomial,
}


def get_sbox(s, name=None, input_casts=[], output_casts=[], output_length=None) -> Union[S_box, S_box_fp]:
    """Turns its input into an object of the S_box class.

    If it is already an S_box instance, simply returns its
    input. Otherwise, builds the lookup table, and then create the
    corresponding S_box instance.

    Args:
        s: an object of a class that can be turned into an S_box.
        name: the name to give the object. If none is provided, one will be picked using `sboxU_SBOXES_COUNTER`.
        input_casts: a list of casts that are allowed for this S_box.
        output_cast: the function to apply to the integer output when querying the LUT.
        output_length: an integer specifying the number of output branches, if s is a F2-sbox
    """

    if isinstance(s, (S_box)):
        if name != None:
            sprime = S_box(name=name)
        else:
            sprime = S_box(name=s.name)
        (<S_box>sprime).set_inner_sbox(<cpp_S_box>(dereference((<S_box>s).cpp_sb)))
        return sprime
    elif isinstance(s, (S_box_fp)):
        sprime = S_box_fp(name=s.name)
        (<S_box_fp>sprime).set_inner_sbox(<cpp_S_box_fp>(dereference((<S_box_fp>s).cpp_sb)))
        return sprime
    else:
        t = type(s)
        output = None
        if t in SBOXU_TYPE_TO_FACTORY.keys():
            output = SBOXU_TYPE_TO_FACTORY[t](s, name, input_casts, output_casts)
        elif isinstance(s, Polynomial):
            # this separate test is needed because `Polynomial` is not a real type, it is a collection of types
            output = SBOXU_TYPE_TO_FACTORY[Polynomial](s, name, input_casts, output_casts)
        elif hasattr(s, "get_sbox"):
            output = s.get_sbox()
        else:
            raise NotImplementedError("Cannot build an Sbox from this input type")
        ## If it is a F2-sbox, check if the output size has been set
        if isinstance(output, (S_box)):
            if output_length is not None:
                # Check if the output size the user wants against the one already set
                prev_out_length = output.get_output_length()
                if output_length >= prev_out_length :
                    dereference((<S_box>output).cpp_sb).set_output_length(output_length)
                else :
                    raise Exception(f"Tried to provide an output_length with value {output_length} when building S_box from object {repr(s)}, while the output length should be at least {prev_out_length} bits to represent the highest element from the LUT")
        return output

# !SUBSECTION! Other basic structures

def identity_S_box(length) -> S_box:
    """Returns an S_box instance corresponding to the identity
    function, i.e. the one mapping x to itself.

    """
    return get_sbox(list(range(0, length)))


cdef S_box pyx_F2_trans(BinWord k, n):
    """Wrapper for the `cpp_translation` function. """
    result = S_box(name="Add_{}".format(k))
    result.set_inner_sbox(cpp_translation(k, n))
    return result


def F2_trans(BinWord additive_cstte, field=None, bit_length=None) -> S_box:
    """Returns an S_box containing the lookup table of a simple XOR over a given field extension of F_2.

    If additive_cstte is an integer, then either `field` or `bit_length` must be set. If it is a field element, both `field` and `bit_length` will be ignored.
    
    Args:
        additive_cstte: the constant to add. Can be a field element or an integer. If an integer, then the field used must be specified.
        field: the field in which the multiplication must be made if `additive_cstte` is an integer.
        bit_length: the bit-length to use for both the input and output if `additive_cstte` is an integer.

    Returns:
        An S_box instance
    """
    if isinstance(additive_cstte, (int, sage_Integer)):
        k = additive_cstte
        if isinstance(bit_length, (int, sage_Integer)):
            n = bit_length
        elif "degree" in dir(field): # case of a field
            n = field.degree()
        else:
            inputs = {"field": field, "bit_length": bit_length}
            raise Exception("If `additive_cstte` is an integer then either `field` or `bit_length` must be specified, instead, got {}".format(inputs))
    else: # case where the additive constant is a finite field element
        k = ffe_to_int(additive_cstte)
        n = additive_cstte.parent().degree()
    return pyx_F2_trans(k, n)

# !SUBSECTION! Cycle decomposition

def cycle_decomposition(s):
    """
    The cycle decomposition of a permutation, is given by a list of cyclic permutations with disjoint support. The permutation is then equal to the composition of all its cycles.

    Args :
        s: an S-boxable object over F_2
    
    Returns :
        list: A list of lists corresponding to the list of the cycles of `s`.
    """
    sb=get_sbox(s)
    result = cpp_cycle_decomposition(dereference((<S_box>sb).cpp_sb))
    return result
