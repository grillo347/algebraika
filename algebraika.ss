;;Copyright 2026 Esteban Alfaro
;;
;;Licensed under the Apache License, Version 2.0 (the "License");
;;you may not use this file except in compliance with the License.
;;You may obtain a copy of the License at
;;
;;    http://www.apache.org/licenses/LICENSE-2.0
;;
;;Unless required by applicable law or agreed to in writing, software
;;distributed under the License is distributed on an "AS IS" BASIS,
;;WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
;;See the License for the specific language governing permissions and
;;limitations under the License.
;;=================================================================================

;; Linear algebra procedures in Scheme (some, such as vector-sort, are specific for Chez Scheme.
;; November 2026

;;----------------------------------------
;; INPUT-OUTPUT

;; read a .dat file with ncols numeric columns as vector of vectors
(define (read-columns file ncols)
  ;; read all rows
  (call-with-input-file file
    (lambda (port)

      (define (read-row)
        (let loop ((i 0) (row '()))
          (if (= i ncols)
              (reverse row)
              (let ((x (read port)))
                (if (eof-object? x)
                    x
                    (loop (+ i 1)
                          (cons x row)))))))

      (define (read-all rows)
        (let ((row (read-row)))
          (if (eof-object? row)
              (reverse rows)
              (read-all (cons row rows)))))

      ;; convert the columns to vector of vectors
      (let ((columns (transpose-list (read-all '()))))
        (list->vector
         (map list->vector columns))))))
         
;;use:(define data (read-columns "data.dat" 3))

;; write one vector as column in a .dat file 
(define (write-vector file x)
  (let ((n (vector-length x)))
    (call-with-output-file file
      (lambda (out)
        (do ((i 0 (+ i 1)))
            ((= i n))
          (display (vector-ref x i) out)
          (display "\t" out)          
          (newline out))))))

;;use mode:
;(define x (vector 1.0 2.0 3.0 4.0))
;(write-vector "file.dat" x)

;; write two vectors as columns in a .dat file 
(define (write-vectors file x y)
  (let ((n (vector-length x)))
    (call-with-output-file file
      (lambda (out)
        (do ((i 0 (+ i 1)))
            ((= i n))
          (display (vector-ref x i) out)
          (display "\t" out)
          (display (vector-ref y i) out)
          (newline out))))))

;;use mode:
;(define x (vector 1.0 2.0 3.0 4.0))
;(define y (vector 2.0 3.5 1.2 5.0))
;(write-vectors "file.dat" x y)

;; write two lists as columns in a .dat file 
(define (write-lists file x y)
  (call-with-output-file file
    (lambda (out)
      (let loop ((x x) (y y))
        (if (or (null? x) (null? y))
	    'done
            (begin
              (display (car x) out)
              (display "\t" out)
              (display (car y) out)
              (newline out)
              (loop (cdr x) (cdr y))))))))
                         
;;use mode:
;;(define x '(1 2 3 4 5))
;;(define y '(2 4 1 3 5))
;;(write-lists "file.dat" x y)


;;----------------------------------------
;;BASIC MATH

;; returns a random float f in the range mini <= f < maxi
(define random-range
  (lambda (mini maxi)
    (+ mini (* (random 1.0) (- maxi mini)))))

;; sum elements of a vector
(define sum
  (lambda (x)
    (let ([n (vector-length x)]
	  [s 0])
      (do ([i 0 (+ i 1)])
	  ((= i n) s)
	(set! s (+ (vector-ref x i) s))))))

;; return the mean value of a vector
(define mean
  (lambda (x)
    (/ (sum x) (vector-length x))))
    
;; return the median value of a vector 
(define median
    (lambda (x)
      (let ([n (vector-length x)]
	    [s (vector-sort < x)]) ;vector-sort is for Chez implementation
	(if (odd? n) (vector-ref s (/ (- n 1) 2))
	    (/ (+ (vector-ref s (/ n 2)) 
		  (vector-ref s (- (/ n 2) 1))) 2)))))
 
;;return absolute value of a number
(define abso 
    (lambda (num)
       (if (< num 0) (* num -1)
           num)))

;;return the non-negative n-power of base 
(define pow
   (lambda (base n)
      (if (= n 0) 1
          (do ([i 1 (+ i 1)]
               [res base (* res base)])
             ((= i n) res)))))

;;----------------------------------------
;;NUMBERS

;;return a number number between -1 and 1 not end-inclusive as a fraction
(define rand11
   (lambda ()
      (if (= (random 2) 1) (/ (* (random 100) -1) 100) (/ (random 100) 100))))
	
;;----------------------------------------
;;CREATE MATRICES

;; create an unspecified matrix of size nrows x ncols (matrix is a vector of vectors)
(define matrix 
  (lambda (nrows ncols)
    (do ([m (make-vector nrows)]
	 [i 0 (+ i 1)])
	((= i nrows) m)
      (vector-set! m i (make-vector ncols)))))

;; create a matrix nrows x ncols with random floats in the interval [0.0, maxi) 
(define matrix-rand
  (lambda (nrows ncols maxi)
    (do ([m (make-vector nrows)]
	 [i 0 (+ i 1)])
	((= i nrows) m)
      (vector-set! m i (do ([n (make-vector ncols)]
      			    [i 0 (+ i 1)])
      	                   ((= i ncols) n)
      	                 (vector-set! n i (random maxi)))))))
      	                 
;; create a matrix nrows x ncols with random floats in the interval [mini, maxi) 
(define matrix-rand-range
  (lambda (nrows ncols mini maxi)
    (do ([m (make-vector nrows)]
	 [i 0 (+ i 1)])
	((= i nrows) m)
      (vector-set! m i (do ([n (make-vector ncols)]
      			    [i 0 (+ i 1)])
      	                   ((= i ncols) n)
      	                 (vector-set! n i (random-range mini maxi)))))))
   	                    

;;----------------------------------------
;; OPERATIONS WITH MATRICES

;; return the cartesian product between vectors within a matrix M
(define cartesian
  (lambda (M)
    (let* ([k (vector-length M)] ;number of vectors
	   [n (vector-length (vector-ref M 0))] ;elements by vector
	   [total (do ([i 0 (+ i 1)]
		       [cont 1 (* cont n)]) ;total: total of combinations = n^k
		      ((>= i k) cont))]
	   [R (matrix total k)]) ;resulting matrix from the cartesian product 
      (do ([i 0 (+ i 1)])
	  ((>= i total) R)
	(let ([temp i])
	  (do ([j (- k 1) (- j 1)]
	       [idx temp (quotient idx n)])
	      ((< j 0))
	    (let ([col (remainder idx n)]
		  [rowR (vector-ref R i)]
		  [rowM (vector-ref M j)])
	      (vector-set! rowR j (vector-ref rowM col)))))))))

;; return the transpose of a list of lists m as a list
(define transpose-list
  (lambda (m)
    (if (null? (car m))
	'()
	(cons (map car m)
              (transpose-list (map cdr m))))))
              
;; sum two matrices x and y. 
(define sum-matrices 
    (lambda (x y) ;x: matrix 1, y: matrix 2
      (let  ([nrowsx (vector-length x)] ;nrows of x
	     [nrowsy (vector-length y)] ;nrows of y
	     [ncolsx (vector-length (vector-ref x 0))] ;ncols of x  
	     [ncolsy (vector-length (vector-ref y 0))]) ;ncols of y
	(if (and (= nrowsx nrowsy) (= ncolsx ncolsy))
	    (let ([z (matrix nrowsx ncolsx)]) ;result matrix z
	      (do ([i 0 (+ i 1)])
		  ((= i nrowsx) z)
		(let ([rowx (vector-ref x i)]
		      [rowy (vector-ref y i)])
		  (do ([j 0 (+ j 1)])
		      ((= j ncolsx))
		    (vector-set! (vector-ref z i) j
		    		 (+ (vector-ref rowx j) 
		    		     (vector-ref rowy j)))))))
	    (display "Error: matrices with different size!\n")))))


;; multiply a matrix by a real number
(define product-real-matrix
   (lambda (num x) ;num: real number, x: matrix
       (let* ([nrowsx (vector-length x)]
       	      [ncolsx (vector-length (vector-ref x 0))]
       	      [z (matrix nrowsx ncolsx)])
       	    (do ([i 0 (+ i 1)])
       	        ((= i nrowsx) z)
       	       (do ([j 0 (+ j 1)])
       	           ((= j ncolsx))
       	          (vector-set! (vector-ref z i) j 
       	              (* num (vector-ref (vector-ref x i) j))))))))
    
    
;; Dot product (or scalar product) between two vectors (result is a number)

(define dot-product
  (lambda (x y) ; input vectors, x and y. ( x and y should to have the same size)
    (let ([nx (vector-length x)]
          [res 0])
        (if (= nx (vector-length y))
            (do ([i 0 (+ i 1)])
                ((= i nx) res)
              (set! res (+ res 
                           (* (vector-ref x i) 
                              (vector-ref y i)))))
           (display "Error: vectors with different size\n")))))
           
;; Product of two matrices a and b

(define matrix-product
  (lambda (a b)
     (let* ([nrowsa (vector-length a)]
            [ncolsb (vector-length (vector-ref b 0))]
            [res (matrix nrowsa ncolsb)])
         (do ([i 0 (+ i 1)])
             ((= i nrowsa) res)
           (do ([j 0 (+ j 1)])
               ((= j ncolsb))
             (let* ([rowa (vector-ref a i)]
                    [blist (map vector->list (vector->list b))] ;convert b into list of list
                    [colb (vector-ref (list->vector (map list->vector (transpose-list blist))) j)]) ;transform column of b to raw
                 (vector-set! (vector-ref res i) j (dot-product rowa colb))))))))
                   
