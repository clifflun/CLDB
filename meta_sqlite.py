import pandas as pd
import numpy as np
import sqlite3 as sq
from sqlalchemy import create_engine
import glob
import os
import re
from datetime import date



pd.set_option('display.expand_frame_repr', False)


db_name = 'GREGoR_052224'

def write_to_DB(fn):
	df = pd.read_csv(fn, sep='\t')
	df = df[['pt_id', 'sex', 'phenotype']]
	print(df)
	engine = create_engine('sqlite:///GREGoR_052224.sqlite')
	df.to_sql('GG_meta', con=engine, if_exists='append', index=False)
		

def create_index():
	conn = sq.connect('GREGoR_052224.sqlite')
	cursor = conn.cursor()
	_list = ['pt_id', 'sex', 'phenotype']
	for i in _list:
		print(i)
		cursor.execute(f'CREATE INDEX if NOT EXISTS {i}_index ON GG_meta ({i})')
	conn.commit()
	conn.close()

def query():
	conn = sq.connect(f'GREGoR_052224.sqlite')
	df = pd.read_sql('select * from GG_meta where 1=1 LIMIT 100 OFFSET 0', conn)
	conn.close()
	return df

def delete():
	conn = sq.connect('GREGoR_052224.sqlite')
	cursor = conn.cursor()	
	cursor.execute('DROP TABLE IF EXISTS GG_meta')
	conn.commit()
	conn.close()
	print('deleted table')


def update():
	conn = sq.connect('GREGoR_052224.sqlite')
	cursor = conn.cursor()
	
	cursor.execute('UPDATE GG_meta SET is_proband = (CASE WHEN pt_id IN ("SAMPLE_06", "SAMPLE_07", "SAMPLE_08", "SAMPLE_09", "SAMPLE_10", "SAMPLE_11", "SAMPLE_12", "SAMPLE_13", "SAMPLE_14") THEN 0 ELSE is_proband END) ')
	conn.commit()
	conn.close()


def main():

	delete()
	write_to_DB('./meta/gregor_meta.tsv')
	create_index()
	df=query()
	print(df)


if __name__ == '__main__':
	main()