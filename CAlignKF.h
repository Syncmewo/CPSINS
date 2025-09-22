#include "..\CPSINS\PSINSCore\PSINS.h"

typedef struct {

	int Set_Flag;

	CVect3 eb;       //陀螺零偏
	CVect3 db;       //加表零偏

	CMat3 Kg;        //陀螺刻度系数矩阵
	CMat3 Ka;        //加表刻度系数矩阵
	CVect3 Ka2;      //加表二次项系数

	CVect3 Inner_lvx;//内杆臂
	CVect3 Inner_lvy;
	CVect3 Inner_lvz;

	double tGA;      //陀螺-加表间延迟

}IMU_Error_Data;

class CAlignvn :public CKalman
{
public:
	CVect3 pos0;
	CQuat qnb;

	CAlignvn();
	void Init(const CSINS& sins0);

	void TimeUpdate(double ts);
	void MeasUpdate();

	void SetFtSins(CSINS& sins);
	void SetKFHk();
	void SetMeasVn(CSINS& sins);
	void FeedBack(CSINS& sins);


	virtual void SetFt(int nnq) {};			// process matrix setting
	virtual void SetHk(int nnq) {};			// measurement matrix setting
	virtual void SetMeas(void) {};				// set measurement
	virtual void Feedback(int nnq, double fbts) {};	// state feedback
};

int PSINS_Alignvn_Init(CAlignvn& KF, CSINS& SINS0);